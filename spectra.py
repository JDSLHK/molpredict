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

import os
import shutil
import subprocess
import tempfile

# 常见 ProteoWizard 安装位置（与 S-003 ms-viewer 保持一致）
MSCONVERT_CANDIDATES = [
    r"E:\programs\ProteoWizard\msconvert.exe",
    r"C:\Program Files\ProteoWizard\ProteoWizard 3.0\msconvert.exe",
    r"C:\Program Files (x86)\ProteoWizard\ProteoWizard 3.0\msconvert.exe",
    r"C:\Program Files\ProteoWizard\ProteoWizard 3.0.2\msconvert.exe",
]

SUPPORTED_EXT = (".raw", ".mzxml", ".mzml", ".wiff")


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
    """找一个可用的 msconvert.exe，找不到返回空串。"""
    for cand in MSCONVERT_CANDIDATES:
        if os.path.exists(cand):
            return cand
    which = shutil.which("msconvert")
    return which or ""


MS_OUT_EXT = ".mzML"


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
    """
    return [
        msconvert, src, "-o", out_dir, "--mzML",
        "--mz64", "--inten64",
        "--filter", "peakPicking vendor",
    ]


def ensure_readable(path: str) -> str:
    """保证有一个可读的 mzXML/mzML。.raw 会先转换。

    Returns: 可读文件路径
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
    msconvert = find_msconvert()
    if not msconvert:
        raise SpectrumUnavailableError(
            "要读 .raw 需要 ProteoWizard msconvert。"
            "没找到 msconvert.exe。请装 ProteoWizard，"
            "或先把 .raw 转成 .mzXML 再用。"
        )

    out_dir = tempfile.mkdtemp(prefix="s005_")
    out_ext = MS_OUT_EXT
    base = os.path.splitext(os.path.basename(path))[0]
    cmd = build_msconvert_cmd(msconvert, path, out_dir)
    try:
        p = subprocess.run(cmd, capture_output=True, text=True, timeout=1800)
    except subprocess.TimeoutExpired:
        raise SpectrumUnavailableError("msconvert 转换超时（超过 30 分钟）")
    if p.returncode != 0:
        tail = (p.stderr or "")[-400:]
        raise SpectrumUnavailableError(f"msconvert 转换失败：{tail}")

    out_path = os.path.join(out_dir, base + out_ext)
    if not os.path.exists(out_path):
        # ⚠️ msconvert 有些情况会「跳过文件但返回 0」（比如文件被占用、
        #    或输入格式认不出来）。所以不能只看 returncode，必须验产物。
        #    报错时把目录里的实际内容列出来，否则用户和我都只能靠猜。
        try:
            got = os.listdir(out_dir)
        except OSError:
            got = []
        raise SpectrumUnavailableError(
            f"msconvert 没有生成预期文件。\n"
            f"期望：{out_path}\n"
            f"实际目录内：{got or '（空）'}\n"
            f"如果是空目录，可能是文件正被其它程序占用，或 msconvert 认不出这个文件。"
        )
    return out_path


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
