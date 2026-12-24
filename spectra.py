"""读谱图文件：把 .raw / .mzXML / .mzML 变成「这个 m/z 的同位素峰」。

这一层只负责「io + 找峰」，不做任何化学判断。
判断逻辑在 isotopes.py（提取簇）和 solve.py（推分子式）。

依赖策略
--------
- .mzXML / .mzML：用 pyteomics（成熟、稳）。没装就报清楚的错。
- .raw：调 ProteoWizard msconvert 转成 mzXML 再读。
  路径探测逻辑照抄 S-003 ms-viewer 的成熟做法，不重新发明。
"""

from __future__ import annotations

import glob
import hashlib
import os
import re
import shutil
import subprocess
import tempfile
import threading
import time

# 常见 ProteoWizard 安装位置（与 S-003 ms-viewer 保持一致）
MSCONVERT_CANDIDATES = [
    r"E:\programs\ProteoWizard\msconvert.exe",
    r"C:\Program Files\ProteoWizard\ProteoWizard 3.0\msconvert.exe",
    r"C:\Program Files (x86)\ProteoWizard\ProteoWizard 3.0\msconvert.exe",
    r"C:\Program Files\ProteoWizard\ProteoWizard 3.0.2\msconvert.exe",
]

SUPPORTED_EXT = (".raw", ".mzxml", ".mzml", ".wiff")

# ── 启动 msconvert 时别弹那个黑框（2026-12-24 泰哥反馈）──────────────
# 🚨 现象：转换一开始，屏幕上多出一个标题为「E:\programs\ProteoWizard\
#    msconvert.exe」的窗口，里面**全黑**，什么也没有，还能最小化/关闭。
#
# 为什么会有这个窗口
# -----------------
# msconvert.exe 是**控制台子系统程序**（PE 头里 Subsystem = CONSOLE）。
# 从 MolPredict.exe 这种 GUI 子系统进程里用 Popen 启动它时，Windows 必须
# 给它一个控制台 —— 于是新建一个窗口。
#
# 为什么是全黑的
# -------------
# 我们把它的 stdout/stderr 都接到了 PIPE 上，控制台收不到任何字节，
# 所以是空的。用户看到一个纯黑窗口，比看到有输出的窗口更让人以为坏了。
#
# 为什么用 CREATE_NO_WINDOW 而不是 STARTUPINFO(SW_HIDE)
# -----------------------------------------------------
# SW_HIDE 只是「创建后立刻藏起来」，窗口仍会被创建、仍会在任务栏闪一下，
# 而且子进程可以用 ShowWindow 把自己再显出来。CREATE_NO_WINDOW 是让
# 系统**根本不创建**控制台窗口，更彻底。两个一起用也没坏处，这里只用前者
# 是为了少一层结构体。
#
# 非 Windows 平台这个常量不存在，给 0（Popen 认得 0 = 无特殊标志）。
_CREATE_NO_WINDOW = getattr(subprocess, "CREATE_NO_WINDOW", 0)

# Windows 上还要显式告诉系统「别用这个父进程的控制台」。
# DETACHED_PROCESS 会让子进程完全没有控制台，但那样某些程序会以为自己
# 是服务而改变行为；CREATE_NO_WINDOW 是微软给 GUI 程序调命令行工具时的
# 推荐做法，保留控制台对象（只是不显示），行为最接近手动在 cmd 里跑。



class SpectrumUnavailableError(Exception):
    """读不到谱图数据时抛这个，界面层显示 message。"""


# ── MS2 索引缓存（2026-12-22 加）────────────────────────────────────
# 为什么要缓存：一份 26 MB 的 mzXML 有近万张 MS2。
# 每查一个 m/z 都要把整个文件流式扫一遍，实测 6.8 秒/次 —— 界面点一下等 7 秒不可接受。
#
# 做法：第一次查 MS2 时把所有 MS2 的 (scan, rt, precursor, peaks) 一次性读进内存，
# 之后每个查询只在内存里筛。代价是内存（约几百 MB），换来秒级响应。
#
# ⚠️ 只缓存 MS2，不缓存 MS1 —— MS1 谱很大（一张上千峰），
#    全缓存会吃掉几个 GB，而且 MS1 查询本来就只需要找最强的那张，
#    流式扫一遍的代价可以接受（实测 1~2 秒）。
_MS2_CACHE: dict[str, list[dict]] = {}


def _file_key(path: str) -> str:
    st = os.stat(path)
    return f"{os.path.abspath(path)}|{st.st_size}|{st.st_mtime_ns}"


def _build_ms2_index(path: str) -> list[dict]:
    """把文件里所有 MS2 读进内存（只留必要字段）。"""
    readable = ensure_readable(path)
    ext = os.path.splitext(readable)[1].lower()

    if ext == ".mzxml":
        from pyteomics import mzxml as reader_mod
        iterator = reader_mod.read(readable)
    elif ext == ".mzml":
        from pyteomics import mzml as reader_mod
        iterator = reader_mod.read(readable)
    else:
        raise SpectrumUnavailableError(f"内部错误：不该走到这里（{ext}）")

    out = []
    with iterator as rf:
        for s in rf:
            lvl = s.get("msLevel", 1) if ext == ".mzxml" else s.get("ms level", 1)
            if lvl != 2:
                continue
            pm, z = _ms2_precursor(s, ext)
            if pm is None:
                continue
            ints = s["intensity array"]
            if len(ints) == 0:
                continue
            out.append({
                "scan": s.get("num") if ext == ".mzxml" else _mzml_scan_num(s),
                "rt": _ms2_rt(s, ext),
                "precursor_mz": pm,
                "charge": z,
                "total_intensity": float(sum(ints)),
                "peaks": list(zip(s["m/z array"].tolist(), ints.tolist())),
            })
    return out


def get_ms2_index(path: str) -> list[dict]:
    """拿 MS2 索引（带缓存）。"""
    readable = ensure_readable(path)
    key = _file_key(readable)
    if key not in _MS2_CACHE:
        _MS2_CACHE[key] = _build_ms2_index(readable)
    return _MS2_CACHE[key]


# ── MS1 索引缓存 ────────────────────────────────────────────────────
# 实测：一份 26 MB 的 mzXML，找一次 MS1 要流式扫全文件（约 1.5 秒）。
# 界面每查一个 m/z 就等 1.5 秒，连着调几个峰就明显卡。
#
# 缓存整个 MS1（m/z + 强度数组）。实测 980 张 MS1 约占 200 MB，可接受。
_MS1_CACHE: dict[str, list[dict]] = {}


def _build_ms1_index(path: str) -> list[dict]:
    readable = ensure_readable(path)
    ext = os.path.splitext(readable)[1].lower()
    if ext == ".mzxml":
        from pyteomics import mzxml as reader_mod
        iterator = reader_mod.read(readable)
        get_level = lambda s: s.get("msLevel", 1)
        get_num = lambda s: s.get("num")
        get_rt = lambda s: float(s.get("retentionTime", 0.0) or 0.0)
    elif ext == ".mzml":
        from pyteomics import mzml as reader_mod
        iterator = reader_mod.read(readable)
        get_level = lambda s: s.get("ms level", 1)
        get_num = lambda s: _mzml_scan_num(s)
        get_rt = lambda s: _mzml_rt(s)
    else:
        raise SpectrumUnavailableError(f"内部错误：不该走到这里（{ext}）")

    out = []
    with iterator as rf:
        for s in rf:
            if get_level(s) != 1:
                continue
            out.append({
                "scan": get_num(s),
                "rt": get_rt(s),
                "mz": s["m/z array"],
                "intensity": s["intensity array"],
            })
    return out


def get_ms1_index(path: str) -> list[dict]:
    readable = ensure_readable(path)
    key = _file_key(readable)
    if key not in _MS1_CACHE:
        _MS1_CACHE[key] = _build_ms1_index(readable)
    return _MS1_CACHE[key]


def clear_cache():
    """释放缓存（界面切换文件时调，或退出时调）。"""
    _MS1_CACHE.clear()
    _MS2_CACHE.clear()


def find_msconvert() -> str:
    """找一个可用的 msconvert.exe，找不到返回空串。

    查找顺序：用户在弹窗里指定过的 → 常见安装位置 → PATH。
    用户指定的排最前，因为装了两个版本、或装在 D 盘时，
    只有用户自己知道该用哪个。
    """
    if _MSCONVERT_OVERRIDE and os.path.exists(_MSCONVERT_OVERRIDE):
        return _MSCONVERT_OVERRIDE
    for cand in MSCONVERT_CANDIDATES:
        if os.path.exists(cand):
            return cand
    which = shutil.which("msconvert")
    return which or ""


# 用户在弹窗里手动指定的 msconvert 路径（2026-12-24 加）
# 模块级变量而不是参数穿透：ensure_readable 是在 solve.py 深处被调的，
# 一路上加参数会污染所有中间函数签名。
_MSCONVERT_OVERRIDE = ""


def set_msconvert_override(path: str):
    """记住用户指定的 msconvert 路径（空串表示恢复自动查找）。"""
    global _MSCONVERT_OVERRIDE
    _MSCONVERT_OVERRIDE = path or ""


def get_msconvert_override() -> str:
    return _MSCONVERT_OVERRIDE



MS_OUT_EXT = ".mzML"

# ── .raw 转换缓存（2026-12-24 加）────────────────────────────────────
# 🚨 为什么要加（泰哥提「加个进度条」时顺带查出来的真问题）
# ------------------------------------------------------------------
# 原来 ensure_readable() 每调一次就 mkdtemp + 跑一遍 msconvert，没有任何缓存。
# 而一次分析会调它 2~3 次：
#     get_ms1_index() → ensure_readable()   第 1 次
#     get_ms2_index() → ensure_readable()   第 2 次
#     find_mz_spectrum() → get_ms1_index()  命中内存缓存，但 key 用
#                                          _file_key(readable)，路径每次都
#                                          不同 → 内存缓存也失效，第 3 次
#
# 实测同一个 .raw 连续调用两次：
#     第一次 7.8s  -> ...\Temp\s005_xmtdzvn4\Blk_01_POS.mzML
#     第二次 7.9s  -> ...\Temp\s005_jxcr283q\Blk_01_POS.mzML   ← 白转一遍
#
# 更糟的是 mkdtemp 建的目录**从来没人删**：实测累积 38 个、2470 MB。
# 用户每分析一次就复制一份 65 MB 的 mzML 到临时目录，磁盘悄悄被吃掉。
#
# 修法三件事：
#   ① 输出目录按「源文件路径+大小+修改时间」哈希固定下来，不再随机
#   ② 命中缓存且产物存在 → 直接返回，一次分析只转一次
#   ③ 加锁：MS1/MS2 两个索引线程并发进来时，第二个等第一个转完再复用
_CONVERT_CACHE: dict[str, str] = {}
_CONVERT_LOCK = threading.Lock()

CONVERT_DIR_NAME = "MolPredict_convert"


def convert_root() -> str:
    """转换结果的固定根目录。

    放在系统临时目录下而不是用户目录：
      - 临时目录可能被系统清理，本来也不该长期保留 —— 删了重新转就行
      - 不污染用户文档目录
    """
    return os.path.join(tempfile.gettempdir(), CONVERT_DIR_NAME)


def _convert_dir_for(src: str) -> str:
    """按源文件身份算一个固定子目录名。

    用「绝对路径 + 大小 + mtime」哈希，而不是只用文件名：
    两份同名不同目录的 .raw（比如 POS/NEG 各一份）要分开缓存。
    """
    st = os.stat(src)
    ident = f"{os.path.abspath(src).lower()}|{st.st_size}|{st.st_mtime_ns}"
    h = hashlib.sha1(ident.encode("utf-8")).hexdigest()[:16]
    base = re.sub(r"[^0-9A-Za-z_.-]", "_", os.path.splitext(os.path.basename(src))[0])
    return os.path.join(convert_root(), f"{base}_{h}")


def cached_readable(path: str) -> str:
    """已转换好的产物路径；没有则返回空串。

    界面选一个 .raw 时先问这个 —— 有缓存就不用真转，直接提示
    「已转换过，直接用」。
    """
    if os.path.splitext(path)[1].lower() in (".mzxml", ".mzml"):
        return path if os.path.exists(path) else ""
    if not os.path.exists(path):
        return ""
    try:
        d = default_convert_dir(path)
    except OSError:
        return ""
    out = os.path.join(d, os.path.splitext(os.path.basename(path))[0] + MS_OUT_EXT)
    return out if os.path.exists(out) and os.path.getsize(out) > 0 else ""


def default_convert_dir(src: str) -> str:
    """给某个源文件推荐的输出目录（界面弹窗里的默认值）。

    必须是**每个文件一个子目录**，不能直接用 convert_root()：
    不然两份 .raw 转换出来的 .mzML 会撞名（同名不同目录的 POS/NEG 很常见），
    后转的那份会覆盖先转的，缓存判定也会张冠李戴。
    """
    return _convert_dir_for(src)


def build_msconvert_cmd(msconvert: str, src: str, out_dir: str) -> list:
    """构造 msconvert 命令行。

    抽成独立函数是为了能被 --selftest 直接检查（2026-12-24）。
    原来的 bug 就出在这个列表里：输出格式写成了裸参数 out_ext=".mzXML"，
    msconvert 不认位置参数、把它当输入文件忽略，静默走了默认的 --mzML，
    代码却按 .mzXML 去找产物，于是报「转换后没找到」。
    这段逻辑埋在 ensure_readable 里自检没法单独验证，所以拆出来。

    正确写法是传**开关**：--mzML / --mzXML（见 msconvert --help）。
    统一走 mzML：pyteomics 两种都能读，而 .wiff 只能转 mzML，
    少一条分支就少一处出错的地方。

    `-v` 是为了拿进度（2026-12-24 加）：不带它 msconvert 只在结束时
    打印结果；带上它会用 \\r 覆写输出 `writing spectra: 1270/9254`。
    """
    return [
        msconvert, src, "-o", out_dir, "--mzML",
        "--mz64", "--inten64",
        "--filter", "peakPicking vendor",
        "-v",
    ]


# msconvert -v 的进度行：
#   writing spectra: 1270/9254       ← 真正的百分比
#   writing chromatograms: 1/1       ← 色谱图，占比很小
#   writing indexes: 1/0             ← 收尾
_PROG_SPECTRA = re.compile(r"writing spectra:\s*(\d+)\s*/\s*(\d+)")
_PROG_OTHER = re.compile(r"writing (chromatograms|indexes):\s*(\d+)\s*/\s*(\d+)")

# 各阶段在总进度里占的权重（凭实测 7.5s 的耗时分布估的）
# 谱图占绝大部分时间；色谱图和索引几乎是瞬间。
_W_SPECTRA = 0.9
_W_TAIL = 0.1


def _parse_progress_line(line: str):
    """从一行 msconvert 输出里解析出进度。解不出返回 None。

    Returns: (fraction, text) 或 None
    """
    m = _PROG_SPECTRA.search(line)
    if m:
        done, total = int(m.group(1)), int(m.group(2))
        if total > 0:
            return (_W_SPECTRA * done / total,
                    f"正在转换质谱图 {done:,} / {total:,}")
    m = _PROG_OTHER.search(line)
    if m:
        what = "色谱图" if m.group(1) == "chromatograms" else "文件索引"
        done, total = int(m.group(2)), int(m.group(3))
        # 尾段统一按完成度往里推，不要因为 total=0 就卡在 90%
        frac = _W_SPECTRA + _W_TAIL * (min(done / total, 1.0) if total else 0.5)
        return (frac, f"正在写入{what}")
    return None


def _run_msconvert(cmd: list, progress=None, timeout: float = 1800.0,
                   should_stop=None):
    """跑 msconvert，边跑边把进度喂给 progress 回调。

    为什么不能像原来那样 subprocess.run(capture_output=True)：
    那样要等进程结束才拿到全部输出，中间 7 秒界面只能干等，
    连「转了百分之几」都显示不了。

    msconvert 的进度是用 \\r 覆写同一行的（不是 \\n），
    所以只能按字符读、遇到 \\r 或 \\n 就切一行 —— 按行迭代会等到
    整个转换结束才吐出第一行。

    Returns: (returncode, 输出尾部)

    should_stop: 可选回调，返回 True 就杀掉进程、抛「已取消」。
                 大文件转换可能几分钟，不给取消按钮说不过去。
    """
    # ⚠️ creationflags 必须给（2026-12-24）
    # 不给的话 Windows 会给 msconvert 新建一个纯黑的控制台窗口 ——
    # 因为 stdout/stderr 都接到管道了，窗口里一个字都没有，看着像卡死。
    proc = subprocess.Popen(
        cmd,
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,   # 合并，避免两个管道互相阻塞
        text=True,
        encoding="utf-8",
        errors="replace",
        bufsize=0,
        creationflags=_CREATE_NO_WINDOW,
    )

    lines: list[str] = []
    buf: list[str] = []
    deadline = time.monotonic() + timeout
    last_emit = 0.0
    last_frac = 0.0      # ⚠️ 进度必须单调不减，见下面注释

    def _emit(line: str):
        nonlocal last_emit, last_frac
        lines.append(line)
        if len(lines) > 300:
            del lines[:150]
        if progress is None:
            return
        got = _parse_progress_line(line)
        if got is None:
            return
        frac, text = got
        # 🚨 进度不能倒退（2026-12-24 实测发现）
        # --------------------------------------
        # msconvert 收尾阶段会打印：
        #     writing chromatograms: 1/1      → 我算 100%
        #     writing indexes: 1/0            → total=0，我按 50% 兜底 → 95%
        # 结果界面上的进度条从 100% 弹回 95%，看着像卡住重来了。
        # 这几个阶段本来就是瞬间完成，没必要让数字往回走。
        if frac < last_frac:
            frac = last_frac
        last_frac = frac

        # 限流：msconvert 一秒能刷十几次，转成 Qt 信号会淹没主线程
        now = time.monotonic()
        if now - last_emit < 0.05:
            return
        last_emit = now
        progress(frac, text)

    cancelled = False
    try:
        while True:
            if should_stop is not None and should_stop():
                cancelled = True
                proc.kill()
                break
            ch = proc.stdout.read(1)
            if ch == "":
                break
            if ch in ("\r", "\n"):
                line = "".join(buf).strip()
                buf.clear()
                if line:
                    _emit(line)
            else:
                buf.append(ch)
            if time.monotonic() > deadline:
                proc.kill()
                raise SpectrumUnavailableError(
                    f"msconvert 转换超时（超过 {timeout / 60:.0f} 分钟）。"
                    f"文件可能太大，或磁盘太慢。"
                )
        if not cancelled:
            tail = "".join(buf).strip()
            if tail:
                _emit(tail)
    finally:
        try:
            proc.stdout.close()
        except Exception:
            pass
        proc.wait()

    if cancelled:
        raise SpectrumUnavailableError("转换已取消。")

    return proc.returncode, "\n".join(lines[-8:])


# msconvert 失败时真正说明了原因的行。它输出里 80% 是启动 banner
# （format / filters / filenames…），只有这几类行含真正的错误。
_ERR_PAT = re.compile(
    r"\[ReaderFail\]|\[FileFail\]|\[WriterFail\]|\[SpectrumList.*?Fail\]|"
    r"\bError\b|\berror:|cannot |could not |unable to |not found|"
    r"don't know how to read|No such file|Access is denied|拒绝访问",
    re.I,
)


def explain_error(raw: str) -> str:
    """把 msconvert 的英文报错翻成「发生了什么 + 该怎么办」。

    2026-12-24 加。用户看到的是
        [ReaderFail] don't know how to read E:\\...\\x.raw
    这句话既没说明白问题，也没给出下一步。而这个软件的用户是拿仪器
    出数据的人，不是读 ProteoWizard 日志的人。

    只覆盖真正会遇到的几类；认不出来的原样返回（宁可给原文，
    也不能瞎猜一个原因误导人）。
    """
    low = raw.lower()
    if "don't know how to read" in low or "unknown file format" in low:
        return (
            "msconvert 认不出这个文件的内容。\n"
            "常见原因：\n"
            "  · 文件其实不是 .raw，只是改了扩展名\n"
            "  · .raw 文件不完整（拷贝时被中断，或还没从仪器拷完）\n"
            "  · Thermo 的 .raw 需要 Xcalibur 的数据文件格式版本较新，"
            "ProteoWizard 版本太旧读不了 —— 升级 ProteoWizard 试试\n"
            "可以先在 Xcalibur / MassHunter 里打开确认文件是好的。"
        )
    if "access is denied" in low or "拒绝访问" in raw:
        return (
            "文件或输出目录被占用 / 没有权限。\n"
            "最常见的原因：这个 .raw 正在 Xcalibur、MassHunter 或"
            "别的软件里打开着。先把那程序里的文件关掉再试。\n"
            "如果输出目录在 C 盘根目录或系统目录，换一个自己的目录。"
        )
    if "no such file" in low or "cannot find" in low or "系统找不到" in raw:
        return "找不到文件。可能在选择之后被移动、重命名或删除了。"
    if "disk" in low and ("full" in low or "space" in low):
        return "磁盘空间不足。转换结果和源文件差不多大，换个盘或清理空间。"
    return raw


def distill_error(lines: str) -> str:
    """从 msconvert 的输出里挑出真正说明原因的行。

    🚨 为什么要挑（2026-12-24 实测截图发现）
    --------------------------------------
    直接把最后 8 行贴给用户，看到的是一堆启动 banner：

        msconvert 转换失败（返回码 1）。
        spectrum list filters:
        peakPicking vendor
        chromatogram list filters:
        filenames:
        E:\\...\\_not_a_ms_file.raw
        processing file: E:\\...\\_not_a_ms_file.raw
        [ReaderFail] don't know how to read E:\\...\\_not_a_ms_file.raw

    八行里只有最后一行有用。用户读到的是「转换失败」加一串看不懂的
    配置回显，最该看到的那句被挤到最底下，窗口还得拉高才能看全。

    挑不出来就退回原始输出（宁可多给，不能藏掉信息）。
    """
    if not lines:
        return ""
    keep = []
    for ln in lines.splitlines():
        s = ln.strip()
        if not s:
            continue
        # 「Error processing file X」是 msconvert 的**汇总行**，
        # 它上面那句才是根因（比如 [ReaderFail] don't know how to read）。
        # 两句都留着，用户会以为是两个不同的问题。
        if s.lower().startswith("error processing file"):
            continue
        if _ERR_PAT.search(s):
            keep.append(s)
    if not keep:
        return lines.strip()
    # 同一句重复出现时去重（banner 里的路径常出现三次）
    out = []
    for s in keep:
        if s not in out:
            out.append(s)
    return "\n".join(out[-4:])


def ensure_readable(path: str, progress=None, msconvert: str | None = None,
                    out_dir: str | None = None, force: bool = False,
                    should_stop=None) -> str:
    """保证有一个可读的 mzXML/mzML。.raw 会先转换（带缓存）。

    Args:
        path:       源文件
        progress:   可选回调 progress(fraction|None, 说明文字)。
                    fraction 为 None 表示「进度算不出来」，界面应显示
                    不确定态的忙碌条 + 已用时间。
        msconvert:  指定 msconvert.exe（界面弹窗里用户确认/改过的路径）
        out_dir:    指定转换输出目录（界面弹窗里用户确认/改过的路径）
        force:      忽略缓存重转
        should_stop: 可选回调，返回 True 时中止转换并抛「转换已取消」。
                    大文件要转几分钟，不给取消按钮说不过去。

    Returns: 可读文件路径

    ⚠️ 缓存命中的判定是「产物存在且非空」。只判目录存在是不够的 ——
       msconvert 中途被杀会留下空文件或半截文件，那种状态下读谱会
       报出莫名其妙的解析错误，比重新转一遍难查得多。
    """
    if not os.path.exists(path):
        raise SpectrumUnavailableError(f"文件不存在：{path}")

    ext = os.path.splitext(path)[1].lower()
    if ext not in SUPPORTED_EXT:
        raise SpectrumUnavailableError(
            f"不支持的文件类型 {ext}，只能是 {', '.join(SUPPORTED_EXT)}"
        )

    if ext in (".mzxml", ".mzml"):
        return path

    # .raw / .wiff 需要转换
    msconvert = msconvert or find_msconvert()
    if not msconvert:
        raise SpectrumUnavailableError(
            "要读 .raw 需要 ProteoWizard msconvert。\n"
            "没找到 msconvert.exe。请装 ProteoWizard（proteowizard.sourceforge.io），"
            "装完后重新选一次文件即可；也可以在弹窗里直接指定 msconvert.exe 的位置。\n"
            "或者先把 .raw 转成 .mzXML 再用。"
        )
    if not os.path.exists(msconvert):
        raise SpectrumUnavailableError(
            f"指定的 msconvert 不存在：{msconvert}\n"
            f"请在弹窗里重新指定，或安装 ProteoWizard。"
        )

    base = os.path.splitext(os.path.basename(path))[0]
    target_dir = out_dir or _convert_dir_for(path)
    out_path = os.path.join(target_dir, base + MS_OUT_EXT)
    cache_key = f"{os.path.abspath(path).lower()}|{os.path.abspath(target_dir).lower()}"

    def _hit() -> str:
        hit = _CONVERT_CACHE.get(cache_key)
        if hit and os.path.exists(hit) and os.path.getsize(hit) > 0:
            return hit
        if os.path.exists(out_path) and os.path.getsize(out_path) > 0:
            _CONVERT_CACHE[cache_key] = out_path
            return out_path
        return ""

    # ── 快路径：缓存命中，不抢锁 ──
    if not force:
        got = _hit()
        if got:
            _touch_dir(target_dir)   # 让清理逻辑知道「这个还在用」
            return got

    # ── 慢路径：抢锁。MS1/MS2 两个线程可能同时进来 ──
    # 后到的那个在锁上等，等到了再查一次缓存 —— 前一个已经转好了。
    with _CONVERT_LOCK:
        if not force:
            got = _hit()
            if got:
                _touch_dir(target_dir)
                return got

        os.makedirs(target_dir, exist_ok=True)
        if progress is not None:
            try:
                size_mb = os.path.getsize(path) / 1e6
                progress(None, f"正在转换 {os.path.basename(path)}（{size_mb:.0f} MB）…")
            except OSError:
                pass

        # 🚨 先转到「暂存子目录」，成功了再改名到最终位置（2026-12-24）
        # ------------------------------------------------------------------
        # 直接让 msconvert 写 out_path 有个隐患：它先创建文件、再往里写。
        # 中途被杀（用户点取消、程序崩了、断电）就留下一个几十 MB 的半截文件。
        # 而缓存判定是「存在且非空」—— 半截文件完全满足这个条件，下次直接
        # 拿去读，pyteomics 抛 "not a well-formed mzML"，用户看到的报错跟
        # 「文件格式不对」一模一样，根本猜不到是上次没转完。
        #
        # 用暂存目录 + os.replace：改名是原子操作，要么是完整成品，
        # 要么根本没有 out_path。半截文件永远只存在于暂存目录里，
        # 失败时连目录一起删掉。
        stage = os.path.join(target_dir, f".staging_{os.getpid()}")
        shutil.rmtree(stage, ignore_errors=True)
        os.makedirs(stage, exist_ok=True)
        cmd = build_msconvert_cmd(msconvert, path, stage)
        try:
            try:
                rc, tail = _run_msconvert(cmd, progress=progress,
                                          should_stop=should_stop)
            except BaseException:
                raise
            if rc != 0:
                raise SpectrumUnavailableError(
                    f"msconvert 转换失败（返回码 {rc}）。\n"
                    f"{explain_error(distill_error(tail))}"
                )
            stage_out = os.path.join(stage, base + MS_OUT_EXT)
            if not os.path.exists(stage_out) or os.path.getsize(stage_out) == 0:
                # ⚠️ msconvert 有些情况会「跳过文件但返回 0」（比如文件被占用、
                #    或输入格式认不出来）。所以不能只看 returncode，必须验产物。
                #    报错时把目录里的实际内容列出来，否则用户和我都只能靠猜。
                try:
                    got = os.listdir(stage)
                except OSError:
                    got = []
                raise SpectrumUnavailableError(
                    f"msconvert 没有生成预期文件。\n"
                    f"期望：{stage_out}\n"
                    f"实际目录内：{got or '（空）'}\n"
                    f"如果是空目录，可能是文件正被其它程序占用，或 msconvert 认不出这个文件。"
                )
            # 同一块盘上 os.replace 是原子的；万一目标被占用会抛 OSError，
            # 下面统一兜成可读的报错。
            os.replace(stage_out, out_path)
        except OSError as e:
            raise SpectrumUnavailableError(
                f"转换结果写入失败：{e}\n目标目录：{target_dir}\n"
                f"可能是磁盘满了，或该目录没有写权限。"
            )
        finally:
            shutil.rmtree(stage, ignore_errors=True)

        _CONVERT_CACHE[cache_key] = out_path
        _touch_dir(target_dir)
        return out_path


def _touch_dir(d: str):
    """更新目录修改时间，让清理逻辑知道它还在被使用。"""
    try:
        os.utime(d, None)
    except OSError:
        pass


def cleanup_convert_cache(keep_days: float = 7.0) -> dict:
    """清掉不再需要的转换产物。返回 {"removed": n, "freed_mb": x}。

    清两类：
      ① 旧版本留下的 s005_* 随机目录 —— 那些永远不会被复用，
         而且实测累积了 38 个、2470 MB
      ② MolPredict_convert 下超过 keep_days 没碰过的条目

    什么时候调：程序启动时（后台线程，不挡界面）和退出时。
    """
    removed = 0
    freed = 0

    def _size(p: str) -> int:
        total = 0
        for root, _, files in os.walk(p):
            for f in files:
                try:
                    total += os.path.getsize(os.path.join(root, f))
                except OSError:
                    pass
        return total

    def _drop(p: str):
        nonlocal removed, freed
        try:
            s = _size(p)
            shutil.rmtree(p, ignore_errors=True)
            if not os.path.exists(p):
                removed += 1
                freed += s
        except OSError:
            pass

    tmp = tempfile.gettempdir()

    # ① 老版本遗留的随机目录
    for d in glob.glob(os.path.join(tmp, "s005_*")):
        if os.path.isdir(d):
            _drop(d)

    # ② 我们自己缓存目录里的过期条目
    root = convert_root()
    if os.path.isdir(root):
        cutoff = time.time() - keep_days * 86400
        for name in os.listdir(root):
            d = os.path.join(root, name)
            if not os.path.isdir(d):
                continue
            try:
                if os.path.getmtime(d) < cutoff:
                    _drop(d)
            except OSError:
                pass

    return {"removed": removed, "freed_mb": round(freed / 1e6, 1)}


def convert_cache_info() -> dict:
    """转换缓存占了多少空间（给界面显示 / 排错用）。"""
    root = convert_root()
    total = 0
    n = 0
    if os.path.isdir(root):
        for name in os.listdir(root):
            d = os.path.join(root, name)
            if not os.path.isdir(d):
                continue
            n += 1
            for r, _, files in os.walk(d):
                for f in files:
                    try:
                        total += os.path.getsize(os.path.join(r, f))
                    except OSError:
                        pass
    return {"count": n, "size_mb": round(total / 1e6, 1), "root": root}



def load_spectra(path: str, ms_level: int = 1, limit: int | None = None):
    """读谱图，返回 [(scan_num, rt_seconds, mz_array, intensity_array), ...]。

    limit 只取前 N 个，避免大文件读太久。
    注意：不要传 limit 来找特定 m/z —— 该 m/z 可能在后面。用 find_mz。
    """
    readable = ensure_readable(path)
    ext = os.path.splitext(readable)[1].lower()

    if ext == ".mzxml":
        try:
            from pyteomics import mzxml as reader_mod
        except ImportError:
            raise SpectrumUnavailableError(
                "读 mzXML 需要 pyteomics：pip install pyteomics"
            )
        out = []
        with reader_mod.read(readable) as rf:
            for s in rf:
                if s.get("msLevel", 1) != ms_level:
                    continue
                out.append(_pack(s))
                if limit and len(out) >= limit:
                    break
        return out

    if ext == ".mzml":
        try:
            from pyteomics import mzml as reader_mod
        except ImportError:
            raise SpectrumUnavailableError(
                "读 mzML 需要 pyteomics：pip install pyteomics"
            )
        out = []
        with reader_mod.read(readable) as rf:
            for s in rf:
                if s.get("ms level", 1) != ms_level:
                    continue
                out.append(_pack_mzml(s))
                if limit and len(out) >= limit:
                    break
        return out

    raise SpectrumUnavailableError(f"内部错误：不该走到这里（{ext}）")


def _pack(s):
    import numpy as np
    return (
        s.get("num"),
        float(s.get("retentionTime", 0.0) or 0.0),
        np.asarray(s["m/z array"], dtype=float),
        np.asarray(s["intensity array"], dtype=float),
    )


def _pack_mzml(s):
    import numpy as np
    rt = 0.0
    for k in ("scanList", "scan"):
        pass
    try:
        rt = float(s["scanList"]["scan"][0].get("scan start time", 0.0))
    except Exception:
        rt = 0.0
    return (
        # ⚠️ 这里也要用 _mzml_scan_num，不能用 s["index"]（2026-12-24）
        # 这是 find_mz_spectrum 的流式分支，不经过 MS1 缓存。
        # 如果只改缓存路径不改这里，同一个文件走不同代码路径会给出
        # 不同的 scan 号 —— 那种 bug 最难查，因为「有时对有时错」。
        _mzml_scan_num(s),
        rt,
        np.asarray(s["m/z array"], dtype=float),
        np.asarray(s["intensity array"], dtype=float),
    )


def find_mz_spectrum(path: str, mz: float, tol_da: float = 0.02,
                     ms_level: int = 1, max_scans: int | None = None):
    """在整个文件里找哪个 MS1 谱含有这个 m/z，返回该 m/z 最强的那个谱。

    Returns:
        {"scan": int, "rt": float, "peaks": [(mz, intensity), ...]} 或 None

    为什么返回「最强」而不是「第一个」：同一个 m/z 可能在很多 scan 里出现，
    取最强的那个，同位素簇最容易提。

    ⚠️ 用 MS1 缓存（2026-12-22）
    ---------------------------
    原来每次调用都流式扫全文件，实测 1.5 秒/次。
    界面连续查几个峰就明显卡。现在走 get_ms1_index()，第一次读进内存后秒回。
    """
    import bisect
    import numpy as np

    idx = get_ms1_index(path)
    if max_scans:
        idx = idx[:max_scans]

    best = None
    best_int = -1.0
    for s in idx:
        mzs = s["mz"]
        ints = s["intensity"]
        i = bisect.bisect_left(mzs, mz)
        # 🚨 必须在整个容差窗口里取**最强**的峰，不能"第一个命中就用"
        # ------------------------------------------------------------
        # 2026-12-23 泰哥截图发现：同一份数据，Xcalibur 显示 RT 4.57 峰顶
        # 的母峰强度 7.97e7，而本程序取到的是 4.16e7（只有 52%），
        # 同位素簇也因此提错。
        #
        # 根因：原来循环顺序是 (i-1, i, i+1)，**第一个落在容差内的就 break**。
        # scan 4196 实测：
        #   j=299  mz=182.0774  I=1.24e6   距 3.76 mDa  ← 被采信（噪声）
        #   j=300  mz=182.0815  I=7.97e7   距 0.27 mDa  ← 真母峰，64 倍强度
        # bisect_left 明明指向 300，但先检查 299 就 break 了，
        # 真峰连看都没看到。
        #
        # 这和 isotopes._nearest_peak() 里踩过的坑是同一个：
        # 质量轴误差只有几 mDa，强度差异却有几十倍，
        # **容差范围内的峰都该比较强度，谁强用谁。**
        #
        # 用 i-2..i+2 而不是 i-1..i+1：容差 0.02 Da 在 m/z 200 附近
        # 可能跨越 2 个峰位（峰间隔约 5-10 mDa），只查 3 个位置会漏。
        for j in range(max(0, i - 2), min(len(mzs), i + 3)):
            if abs(float(mzs[j]) - mz) <= tol_da:
                v = float(ints[j])
                if v > best_int:
                    best_int = v
                    best = {
                        "scan": s["scan"],
                        "rt": s["rt"],
                        "peaks": list(zip(mzs.tolist(), ints.tolist())),
                        "peak_intensity": v,
                    }
    return best


# ── EIC 提取：判断一个 m/z 是不是污染峰的基础（2026-12-24）──────────
def extract_eic(path: str, mz: float, tol_da: float = 0.0007,
                min_intensity: float = 0.0) -> dict:
    """扫全文件的 MS1，把这个 m/z 在每张谱里的强度抽出来，形成 EIC。

    🚨 为什么需要这个（2026-12-24）
    ------------------------------
    泰哥给的污染物判定规则是「在 ±0.0007 的窄窗口里统计峰数、看 RT 跨度」。
    要判断一个 m/z 是不是背景污染，必须先能回答：「这个 m/z 在全梯度上
    是怎么分布的」—— 是只在一小段时间出一两个尖峰（真实代谢物），
    还是从头到尾持续存在（污染）。

    这和 find_mz_spectrum() 是**两个不同的问题**：
      前者问「这个 m/z 最强的那一针长什么样」，
      后者问「这个 m/z 在整条时间轴上怎么变」。
    前者取一张谱，后者必须扫全部。

    Returns:
        {
          "mz": 目标 m/z,
          "tol_da": 容差,
          "points": [(rt, intensity), ...],   每张 MS1 一个点，按 RT 升序
          "n_scans": MS1 总谱数,
          "n_hit": 强度 > 0 的谱数,
          "rt_min": 首个命中谱的 RT,
          "rt_max": 最后一个命中谱的 RT,
          "rt_span": 全梯度 RT 跨度（不是命中跨度，见下）,
          "int_max": 最大强度,
          "rt_at_max": 最大强度所在的 RT,
        }

    ⚠️ rt_span 是**整个梯度**的跨度，不是命中点的跨度。
       判定「是否贯穿全梯度」时，分母必须是整条梯度长度，
       否则一个只在中段出现的峰会被误判成「跨度很大」。
    """
    import bisect
    import numpy as np

    idx = get_ms1_index(path)
    if not idx:
        raise SpectrumUnavailableError("这个文件里没有 MS1 谱。")

    points: list[tuple[float, float]] = []
    hit_rts: list[float] = []
    int_max = 0.0
    rt_at_max = 0.0

    for s in idx:
        mzs = s["mz"]
        ints = s["intensity"]
        rt = float(s["rt"])
        if len(mzs) == 0:
            points.append((rt, 0.0))
            continue

        i = bisect.bisect_left(mzs, mz)
        # 和 find_mz_spectrum 一样：容差窗口内的峰都看，取最强的那个。
        # 窄容差（0.0007）时窗口通常只覆盖 1~2 个峰位，但质量轴有漂移，
        # 多查两个位置成本可忽略、能防止漏掉真实峰。
        best = 0.0
        for j in range(max(0, i - 2), min(len(mzs), i + 3)):
            if abs(float(mzs[j]) - mz) <= tol_da:
                v = float(ints[j])
                if v > best:
                    best = v
        if best < min_intensity:
            best = 0.0
        points.append((rt, best))
        if best > 0:
            hit_rts.append(rt)
            if best > int_max:
                int_max = best
                rt_at_max = rt

    all_rts = [float(s["rt"]) for s in idx]
    return {
        "mz": mz,
        "tol_da": tol_da,
        "points": points,
        "n_scans": len(idx),
        "n_hit": len(hit_rts),
        "rt_min": min(hit_rts) if hit_rts else 0.0,
        "rt_max": max(hit_rts) if hit_rts else 0.0,
        "rt_span": (max(all_rts) - min(all_rts)) if all_rts else 0.0,
        "rt_first": min(all_rts) if all_rts else 0.0,
        "rt_last": max(all_rts) if all_rts else 0.0,
        "int_max": int_max,
        "rt_at_max": rt_at_max,
    }


def _mzml_scan_num(s) -> int:
    """从 mzML 的 spectrum 取「扫描号」，要和 Xcalibur / MassHunter 显示的一致。
    🚨 这里踩过坑（2026-12-24 泰哥指出 scan 差 1）
    --------------------------------
    原来直接用 pyteomics 给的 s["index"]。但 mzML 的 index 是**从 0 开始的
    数组下标**，而仪器的扫描号从 1 开始。实测 Blk_01_POS.raw：

        index=7723  →  id="controllerType=0 controllerNumber=1 scan=7724"

    差了整整 1。泰哥拿 Xcalibur 对，Xcalibur 显示 7724，我们显示 7723。

    正确做法是从 id 里解析 `scan=N`。这个字段是 ProteoWizard 转换时从
    原始 .raw 的控制软件里抄过来的，所以它才是仪器自己的编号。

    为什么不能简单 index + 1：
      - 合并/跳过某些谱时 index 和 scan 的偏移不是常数
      - 有些厂商的 mzML 是 nativeID 格式（如 Thermo 的
        "spectrum=1234"），根本不是 scan=
    所以按 id 解析，解析不出来才退回 index+1（并保证至少是 1）。
    """
    sid = s.get("id") or ""
    # 常见几种写法：
    #   controllerType=0 controllerNumber=1 scan=7724     (ProteoWizard)
    #   spectrum=7724                                       (Thermo nativeID)
    #   scan=7724
    for pat in ("scan=", "spectrum=", "index="):
        i = sid.find(pat)
        if i >= 0:
            j = i + len(pat)
            k = j
            while k < len(sid) and sid[k].isdigit():
                k += 1
            if k > j:
                return int(sid[j:k])
    # 兜底：mzML 的 index 从 0 起，仪器编号从 1 起
    idx = s.get("index")
    return int(idx) + 1 if idx is not None else 0


def _mzml_rt(s) -> float:
    try:
        return float(s["scanList"]["scan"][0]["scan start time"])
    except Exception:
        return 0.0


def read_spectrum_at(path: str, scan_num=None, mz: float | None = None,
                     tol_da: float = 0.02):
    """取一个 MS1 谱：要么指定 scan 号，要么给 m/z 让程序自己找。

    返回 {"scan", "rt", "peaks"}，找不到返回 None。
    """
    if scan_num is not None:
        for s in get_ms1_index(path):
            if str(s["scan"]) == str(scan_num):
                return {
                    "scan": s["scan"],
                    "rt": s["rt"],
                    "peaks": list(zip(s["mz"].tolist(), s["intensity"].tolist())),
                }
        return None
    if mz is not None:
        return find_mz_spectrum(path, mz, tol_da=tol_da)
    raise SpectrumUnavailableError("要么给 scan 号，要么给 m/z")


def _ms2_precursor(s, ext):
    """从 MS2 谱里取母离子 m/z 和电荷，取不到返回 (None, None)。"""
    if ext == ".mzxml":
        p = s.get("precursorMz") or []
        if not p:
            return None, None
        pm = float(p[0].get("precursorMz", 0) or 0)
        z = p[0].get("precursorCharge")
        return (pm if pm > 0 else None), (int(z) if z else None)
    # mzML
    try:
        p = s["precursorList"]["precursor"][0]["selectedIonList"]["selectedIon"][0]
        pm = float(p.get("selected ion m/z", 0) or 0)
        z = p.get("charge state")
        return (pm if pm > 0 else None), (int(z) if z else None)
    except Exception:
        return None, None


def _ms2_rt(s, ext):
    if ext == ".mzxml":
        return float(s.get("retentionTime", 0.0) or 0.0)
    return _mzml_rt(s)




# ── MS2 谱质量：共隔离（co-isolation）检测 ──────────────────────────
NEUTRON = 1.0033548
# C6H13NO2 这类小分子的 M+1 理论值约 7%；碳数越高 M+1 越高。
# 一个 C6 化合物的 MS2 里 +1 峰只有 0.4%，说明母离子几乎没被打碎；
# 若 +1 峰高达 25%，说明隔离窗口里混进了碳数更高的离子。
_CO_ISO_P1_MAX = 15.0    # +1 峰超过这个值 → 共隔离
_CO_ISO_P2_MAX = 3.0     # +2 峰超过这个值 → 共隔离（C6 理论 0.6%）


def assess_ms2_quality(spec: dict) -> dict:
    """判断一张 MS2 谱是否干净（隔离窗口里只选了目标母离子）。

    🚨 为什么需要这个（2026-12-22 泰哥指出 scan 3724 才是对的那张）
    ------------------------------------------------------------
    同一个色谱峰（RT≈3.9 min）上，DDA 打了 6 张 MS2，母离子都标 132.1021，
    但质量差别巨大：

    | scan | 母峰残留 | +1峰 | +2峰 | 真相 |
    |---|---|---|---|---|
    | 3542 | 54.2% | 0.8% | 0% | 干净 |
    | 3575 | 24.8% | **24.8%** | 0.6% | **共隔离**（+1 是 C6 的 3.5 倍） |
    | 3631 | 0.0% | 0% | **27.9%** | **共隔离**（+2 是 C6 的 45 倍） |
    | 3724 | 29.9% | 0.4% | 0% | 干净 |
    | 3812 | 24.3% | 0.3% | 0% | 干净 |
    | 3900 | 23.0% | 0.2% | 0% | 干净 |

    **关键：判据不是「碎片比母离子重多少」，而是「同位素比值像不像这个碳数」。**
    超母离子 +1.0 Da 的峰，可能是 M+1 被打进去（正常），也可能是别的离子；
    只有看它的**强度**才能分清。

    我原来用「超出 1 个中子就放过」—— 这判错了 scan 3575：
    它的 133.1056 强度 24.8%，确实是 +1 位置，但强度是 C6 理论值的 3.5 倍，
    说明那不是 132.1021 的 M+1，**是别的化合物的母离子**。
    """
    peaks = spec.get("peaks") or []
    pm = spec.get("precursor_mz") or 0.0
    if not peaks or pm <= 0:
        return {"clean": True, "p1": 0.0, "p2": 0.0, "residual": 0.0,
                "reasons": []}

    mx = max(i for _, i in peaks) or 1.0
    p1 = max((it / mx * 100 for m, it in peaks
              if abs(m - pm - NEUTRON) <= 0.06), default=0.0)
    p2 = max((it / mx * 100 for m, it in peaks
              if abs(m - pm - 2 * NEUTRON) <= 0.06), default=0.0)
    # 母峰残留：±1.5 Da 内最强峰（含母离子自己）
    residual = max((it / mx * 100 for m, it in peaks
                    if abs(m - pm) <= 1.5), default=0.0)

    reasons = []
    if p1 > _CO_ISO_P1_MAX:
        reasons.append(
            f"M+1 区有一个 {p1:.0f}% 的峰 —— 小分子的 M+1 通常只有 5~10%，"
            f"这么强说明隔离窗口里混进了碳数更高的离子")
    if p2 > _CO_ISO_P2_MAX:
        reasons.append(
            f"M+2 区有一个 {p2:.0f}% 的峰 —— M+2 通常只有母峰的百分之几，"
            f"这么强说明窗口里混进了别的离子")

    return {"clean": not reasons, "p1": p1, "p2": p2,
            "residual": residual, "reasons": reasons}


def find_ms2(path: str, precursor_mz: float, tol_da: float = 0.02,
             rt: float | None = None, rt_window: float | None = None,
             prefer_clean: bool = True):
    """找母离子 ≈ precursor_mz 的 MS2 谱。返回最匹配的那张，没有则 None。

    挑选逻辑的三次修正（都是被真实数据打回来的）
    --------------------------------------------
    **第一版：取最强的那张** → 错。
      m/z 139.1232（MS1 在 RT=0.68 min）挂到 RT=4.66 min 的另一张谱上，
      母离子 139.1428，差 0.02 Da、差 4 分钟，是另一个化合物。
      → 改成按「RT 距离 + 母离子偏差」选最近的。

    **第二版：最近的就行** → 还是错。
      m/z 132.1025 选中 scan 3631，那张谱里有 134.1072（27.9%）的峰，
      碎片比母离子重 2 Da，物理上不可能。
      → 加了「碎片不能比母离子重」的物理约束。

    **第三版（现在）：物理过了还不够，要看是不是共隔离谱**。
      泰哥指出 scan 3724 才是对的那张。一查才发现：同一个色谱峰上
      6 张谱，只有 3724/3812/3900 是干净的；3575 和 3631 都混了别的离子。
      而 3575 的 +1 峰在「合法位置」上（+1.004），物理检查放过了它，
      但它强度 24.8% 是 C6 理论值的 3.5 倍 —— **位置对不代表离子对**。

    **最终判据：排序时把「谱干净」放在「离得近」前面。**
    宁可拿一张 RT 差 0.15 分钟的干净谱，也不拿一张 RT 完全吻合的脏谱 ——
    脏谱的碎片会把正确候选否定掉，比没有谱更糟。
    """
    index = get_ms2_index(path)

    clean_best = None          # 干净谱里最近的
    clean_cost = float("inf")
    dirty_best = None          # 脏谱里最近的（兜底）
    dirty_cost = float("inf")

    for s in index:
        pm = s["precursor_mz"]
        gap = abs(pm - precursor_mz)
        if gap > tol_da:
            continue
        srt = s["rt"]
        if rt is not None and rt_window is not None and abs(srt - rt) > rt_window:
            continue

        # 代价：母离子偏差（折算成分钟）+ RT 偏差
        # 母离子差 0.01 Da 约等于「差 1 分钟」的分量
        cost = gap / 0.01
        if rt is not None:
            cost += abs(srt - rt)

        q = assess_ms2_quality(s)
        rec = dict(s)
        rec["rt_gap"] = abs(srt - rt) if rt is not None else None
        rec["precursor_gap"] = gap
        rec["quality"] = q

        if q["clean"]:
            if cost < clean_cost:
                clean_cost = cost
                clean_best = rec
        else:
            if cost < dirty_cost:
                dirty_cost = cost
                dirty_best = rec

    if prefer_clean and clean_best is not None:
        clean_best["physical_ok"] = True
        return clean_best
    if dirty_best is not None:
        dirty_best["physical_ok"] = False
        return dirty_best
    if clean_best is not None:
        clean_best["physical_ok"] = True
        return clean_best
    return None
