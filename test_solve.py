# -*- coding: utf-8 -*-
"""solve.py + spectra.py 的端到端测试。

分三部分：
  1. 纯 m/z 路径（无文件）—— 已知标准品必须命中
  2. 带真实文件路径 —— 链路必须走通、结果必须自洽
  3. 异常处理 —— 文件不存在/没这个 m/z 时必须优雅降级
"""

import sys, io, os, random, re
sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding="utf-8")

import core, solve, spectra

PASS = FAIL = 0


def check(name, got, expect, tol=None):
    global PASS, FAIL
    if tol is not None:
        ok = abs(got - expect) <= tol
    else:
        ok = got == expect
    print(f"  [{'OK' if ok else 'FAIL'}] {name:<52} {got}")
    if ok:
        PASS += 1
    else:
        FAIL += 1
        print(f"         期望 {expect}")


print("=" * 78)
print("1. 纯 m/z 路径：已知标准品必须命中真值")
print("=" * 78)

# 有 ground truth 的标准品（m/z 用精确计算值，不用文献值）
CASES = [
    ("亮氨酸",   "C6H13NO2",   "[M+H]+", "POS"),
    ("咖啡因",   "C8H10N4O2",  "[M+H]+", "POS"),
    ("葡萄糖",   "C6H12O6",   "[M+H]+", "POS"),
    ("皮质醇",   "C21H30O5",  "[M+H]+", "POS"),
    ("青霉素G",  "C16H18N2O4S", "[M+H]+", "POS"),
]

random.seed(2026)
for name, truth, ad, pol in CASES:
    M = core.monoisotopic_mass(core.parse_formula(truth))
    mz = core.ion_mz(M, ad)
    theo = core.isotope_ratios(core.parse_formula(truth))
    # 模拟实测：真值 + 3% 相对误差（M+1）、8%（M+2）
    m1 = theo["M+1"] * (1 + random.gauss(0, 0.03)) if theo.get("M+1") else None
    m2 = theo["M+2"] * (1 + random.gauss(0, 0.08)) if theo.get("M+2") else None

    r = solve.solve(mz, pol, adduct=ad, observed_m1=m1, observed_m2=m2)
    check(f"{name} 有同位素 → Top1 命中真值", r["top_formula"], truth)


print()
print("=" * 78)
print("2. 加合物换算：不同加合物必须推出不同中性质量")
print("=" * 78)

M = core.monoisotopic_mass(core.parse_formula("C6H12O6"))
for ad, shift in [("[M+H]+", 1.00727646), ("[M+Na]+", 22.98922070),
                  ("[M+NH4]+", 18.03382555), ("[M+K]+", 38.96315791)]:
    mz = core.ion_mz(M, ad)
    r = solve.solve(mz, "POS", adduct=ad)
    check(f"{ad} 推出的中性质量对", r["neutral_mass"], M, tol=1e-6)


print()
print("=" * 78)
print("3. 多电荷加合物（这里曾经有 bug：存成了 (n*H)/n）")
print("=" * 78)

for ad, n_h in [("[M+2H]2+", 2), ("[M+3H]3+", 3)]:
    mz = core.ion_mz(M, ad)
    expected_mz = (M + n_h * 1.00727646) / n_h
    check(f"{ad} m/z 对（vs 手算）", mz, expected_mz, tol=1e-6)
    check(f"{ad} 反算中性质量", core.neutral_mass(mz, ad), M, tol=1e-6)


print()
print("=" * 78)
print("4. 可信度评估：该说 LOW 的时候必须说 LOW")
print("=" * 78)

# 小分子、唯一候选 → high
r = solve.solve(132.1019, "POS")
check("亮氨酸（唯一候选）→ high", r["reliability"], "high")

# 大分子、很多候选、无同位素 → low
r = solve.solve(764.4000, "POS")
check("764 Da 无同位素 → low", r["reliability"], "low")
check("764 Da 无同位素 → 候选数 >20", r["n_candidates_total"] > 20, True)
check("764 Da 无同位素 → 有警告", len(r["warnings"]) > 0, True)

# ⚠️ 关键回归：同位素跟候选完全对不上时，必须判 low
# 踩过的坑：原来只看 softmax 相对置信度，Top1 拿到 100% 就给 HIGH。
# 实际它理论 M+2=5.9%，实测只有 0.8%，差 7 倍，早就该否定。
r = solve.solve(217.0032, "POS", observed_m1=7.3, observed_m2=0.8)
check("同位素与所有候选都不符 → low", r["reliability"], "low")
check("同位素与所有候选都不符 → 说明原因",
      "对不上" in r["reliability_note"], True)

# 反之：同位素吻合时必须敢说 high
M = core.monoisotopic_mass(core.parse_formula("C8H10N4O2"))   # 咖啡因
mz = core.ion_mz(M, "[M+H]+")
theo = core.isotope_ratios(core.parse_formula("C8H10N4O2"))
r = solve.solve(mz, "POS", observed_m1=theo["M+1"], observed_m2=theo["M+2"])
check("咖啡因同位素吻合 → high", r["reliability"], "high")


print()
print("=" * 78)
print("5. 异常处理：不该崩，必须优雅降级")
print("=" * 78)

r = solve.solve(132.1019, "WRONG")
check("模式写错 → 返回 error", "error" in r, True)

r = solve.solve(132.1019, "POS", adduct="[M-H]-")
check("POS 配负离子加合物 → 报错", "error" in r, True)

r = solve.solve(10.0, "POS")
check("m/z 太小 → 报错或空候选",
      "error" in r or not r.get("candidates"), True)

r = solve.solve(99999.0, "POS")
check("m/z 太大 → 报错或空候选",
      "error" in r or not r.get("candidates"), True)

r = solve.solve_from_file(132.1019, r"Z:\不存在的文件.mzXML", "POS")
check("文件不存在 → 降级但仍出结果", bool(r.get("candidates")), True)
check("文件不存在 → 有降级警告", any("降级" in w for w in r.get("warnings", [])), True)

print()
print("=" * 78)
print("6. 真实文件端到端（有的话）")
print("=" * 78)

REAL = r"E:\Python\extractMZ\P1_SR_1.mzXML"
if os.path.exists(REAL):
    r = solve.solve_from_file(549.3446, REAL, "POS")
    check("真实文件 → 找到了谱", "spectrum" in r, True)
    check("真实文件 → 提到了同位素", "isotope" in r, True)
    if "isotope" in r:
        m1 = r["isotope"]["isotopes"]
        check("真实文件 → 同位素簇 >=3 个峰", len(m1) >= 3, True)
        check("真实文件 → 簇质量不为 poor", r["isotope"]["quality"] != "poor", True)
    check("真实文件 → 有候选式", bool(r.get("candidates")), True)

    # 不存在的 m/z 必须优雅降级
    # ⚠️ 断言用「没有」而不是「没找到」（2026-12-28）
    # ----------------------------------------------------
    # 容差改成跟 ppm 走后，这条路径变成了真正会走到的分支：
    # 1234.5678 ± 0.0062 Da，数据里当然没有。文案改成了「这份数据里没有
    # m/z ... 的峰」，比原来的「在文件里没找到」更明确说了是哪份数据、
    # 容差多少 ppm。断言跟着改。
    r2 = solve.solve_from_file(1234.5678, REAL, "POS")
    check("真实文件里没有的 m/z → 降级",
          any("没有 m/z" in w for w in r2.get("warnings", [])), True)
    check("降级警告里写清了容差 ppm",
          any("ppm" in w and "没有 m/z" in w for w in r2.get("warnings", [])), True)
else:
    print(f"  跳过（{REAL} 不存在）")


print()
print("=" * 78)
print("7. 回归：RT 单位 + MS2 母离子物理一致性（2026-12-22 泰哥实测发现）")
print("=" * 78)

HERE = os.path.dirname(os.path.abspath(__file__))
QC = os.path.join(HERE, "testdata", "QC-1_POS.mzXML")
if os.path.exists(QC):
    import spectra

    # ── RT 单位：内部必须是分钟 ──
    idx = spectra.get_ms1_index(QC)
    last_rt = idx[-1]["rt"]
    check("RT 单位是分钟（最后一张应 ≈12 min）",
          11.0 < last_rt < 13.0, True)

    # ── 报告里的 RT 必须标 min 不能标 s ──
    r = solve.solve_from_file(132.1025, QC, "POS")
    rep = solve.format_result(r)
    check("报告里 RT 标 min", "RT=3.96 min" in rep or " min" in rep, True)
    check("报告里没有 'RT=..s' 错误单位",
          __import__("re").search(r"RT=[\d.]+s\b", rep) is None, True)

    # ── MS2 选谱：同一个色谱峰上有 6 张谱，母离子全标 132.1021，
    #    但 3575（+1峰 24.8%）和 3631（+2峰 27.9%）都是共隔离脏谱。
    #    必须选干净的那几张（3542/3724/3812/3900）。 ──
    m2 = r.get("ms2") or {}
    CLEAN_SCANS = {"3542", "3724", "3812", "3900"}
    check("132.1025 选中的是干净谱（不是 3575/3631）",
          str(m2.get("scan")) in CLEAN_SCANS, True)
    check("132.1025 的 MS2 母离子是 132.10",
          abs(m2.get("precursor_mz", 0) - 132.1021) < 0.01, True)
    check("132.1025 的谱标记为干净",
          (m2.get("quality") or {}).get("clean"), True)
    check("132.1025 二级谱能给出候选（不是空）",
          m2.get("n_frags", 0) >= 4, True)

    # ── 共隔离检测本身：6 张谱的 cleanliness 必须逐一判对 ──
    ok_map = {"3542": True, "3575": False, "3631": False,
              "3724": True, "3812": True, "3900": True}
    for scan, want in ok_map.items():
        sp = next((x for x in spectra.get_ms2_index(QC)
                   if str(x["scan"]) == scan), None)
        if not sp:
            continue
        got = spectra.assess_ms2_quality(sp)["clean"]
        check(f"scan {scan} 干净={want}", got, want)

    # ── 反向验证：正常谱不能被误伤（这是第一版判据犯的错）──
    r2 = solve.solve_from_file(317.0564, QC, "POS")
    m2b = r2.get("ms2") or {}
    check("317.0564 的 MS2 正常可用（没被物理检查误伤）",
          m2b.get("n_frags", 0) >= 4, True)
    check("317.0564 Top1 仍是 C10H14N4O4P2",
          r2.get("top_formula"), "C10H14N4O4P2")
else:
    print(f"  跳过（{QC} 不存在）")


# ── scan 号必须和仪器控制软件一致（2026-12-24 泰哥发现差 1）──
# 🚨 这个 bug 的教训：mzML 的 index 从 0 起，仪器扫描号从 1 起。
#    原来直接用 s["index"]，导致显示 7723 而 Xcalibur 显示 7724。
#    用手工构造的假 spectrum 锁住解析逻辑，不依赖真实文件。
print()
print("── scan 编号（mzML index 从 0 起 vs 仪器从 1 起）──")

import spectra

# ① ProteoWizard 常见写法
fake1 = {"id": "controllerType=0 controllerNumber=1 scan=7724", "index": 7723}
check("scan= 写法取仪器编号", spectra._mzml_scan_num(fake1), 7724)

# ② Thermo nativeID 写法
fake2 = {"id": "spectrum=1234", "index": 1200}
check("spectrum= 写法取仪器编号", spectra._mzml_scan_num(fake2), 1234)

# ③ 解析不出来时退回 index+1（至少保证不差 1）
fake3 = {"id": "some-weird-id", "index": 99}
check("无 scan 字段时退回 index+1", spectra._mzml_scan_num(fake3), 100)

# ④ 没有 index 也不该崩
fake4 = {"id": "no-scan-here"}
check("缺 index 时返回 0 而不是抛异常", spectra._mzml_scan_num(fake4), 0)

# ⑤ 真实文件：MS2 的 scan 必须和 mzXML 的 num 对得上
#    （同一个峰走两条路径，编号必须一致 —— 否则用户对不上仪器）
if os.path.exists(QC):
    m2i = spectra.get_ms2_index(QC)
    bad = []
    for x in m2i[:200]:
        # mzXML 的 num 是仪器编号，取它作基准
        if x["scan"] is None or int(x["scan"]) < 1:
            bad.append(x)
    check("QC 文件所有 MS2 编号都 >= 1", len(bad), 0)

    # 和 mzXML 原始 num 逐条比对（前 100 条够验证）
    from pyteomics import mzxml as _mx
    nums = []
    with _mx.read(QC) as rf:
        for sp in rf:
            if sp.get("msLevel", 1) == 2:
                nums.append(int(sp.get("num")))
            if len(nums) >= 100:
                break
    got = [int(x["scan"]) for x in m2i[:100]]
    check("MS2 编号与 mzXML num 完全一致", got, nums)

# ── .raw 转换缓存与错误提炼（2026-12-24）──
# 🚨 教训：ensure_readable 原来没有任何缓存，一次分析会重转 2~3 遍，
#    每遍 7.9 秒，还在临时目录里堆了 38 个 65 MB 的目录（2.4 GB）没人删。
#    这里锁住「同一个源文件必须映射到同一个固定目录」这条不变式 ——
#    它一旦被改坏，缓存就永远命中不了，而且是静默退化（只是变慢），
#    不会报错，只能靠测试发现。
print()
print("── 簇判伪时，同位素分不许给高分（2026-12-28 修的 bug）──")

# 🚨 这个测试守的是什么
# 用户 768.5390 实测暴露的自相矛盾：同一份结果里
#   评分板：同位素吻合 95 分 —— M+1 / M+2 都与理论吻合
#   警告条：M+3 该有 2.28% 却完全没找到，这不是真同位素簇
# 两句话不可能同时成立。根因是 _iso_fit_score 只拿到 obs / theo 两个
# 字典，不知道 check_isotope_shape 已经把这簇判死了。
#
# 修法：把 shape_ok / shape_reasons 传进去，判伪时把分数封到 40。

# ⚠️ 前 6 项要读真实谱图，必须放在「QC 文件存在」的保护里。
# 2026-12-28 第一次写时漏了这层，干净 clone 直接 5 项 FAIL ——
# 而 README 承诺的是「缺文件会跳过，不会崩、也不会假装通过」。
# 该跳就跳，别让缺数据变成红灯。
if os.path.exists(QC):
    res768 = solve.solve_from_file(768.5390, QC, "POS", adduct="[M+H]+", ppm=5)
    _iso768 = res768.get("isotope") or {}
    _g768 = solve.grade_result(res768)

    check("768.5390 的簇确实被判伪（前提成立）",
          _iso768.get("shape_ok"), False)

    # 核心断言：分数必须被压下来。原来这里是 95。
    check("簇判伪 → 同位素分不再 >40",
          _g768["iso_score"] is not None and _g768["iso_score"] <= 40, True)

    # 文案不许再说「都与理论吻合」—— 那正是矛盾的那半句
    check("簇判伪 → 不再说「都与理论吻合」",
          "都与理论吻合" in (_g768["iso_note"] or ""), False)
    check("簇判伪 → 说明里点出不能当依据",
          "不能当依据" in (_g768["iso_note"] or ""), True)

    # 反方向：正常的簇不能被误伤，还得给高分
    res317 = solve.solve_from_file(317.0564, QC, "POS", adduct="[M+H]+", ppm=5)
    _g317 = solve.grade_result(res317)
    check("正常簇（317.0564）仍判 shape_ok",
          (res317.get("isotope") or {}).get("shape_ok"), True)
    check("正常簇仍拿高分（>=85）",
          _g317["iso_score"] is not None and _g317["iso_score"] >= 85, True)
    check("正常簇仍说「都与理论吻合」",
          "都与理论吻合" in (_g317["iso_note"] or ""), True)
else:
    print(f"  跳过 6 项（{QC} 不存在）")

# 直接查函数：不传 shape_ok 时行为不变（向后兼容，别把旧调用点搞坏）
_s_iso_compat, _ = solve._iso_fit_score(
    {"M+1": 50.3, "M+2": 12.4}, {"M+1": 50.3, "M+2": 12.4})
check("不传 shape_ok 时仍给满分（向后兼容）",
      round(_s_iso_compat), 100)

print()
print("── .raw 转换缓存 ──")

import tempfile as _tf

d1 = spectra.default_convert_dir(__file__)
d2 = spectra.default_convert_dir(__file__)
check("同一源文件的输出目录稳定", d1 == d2, True)

# 不同源文件必须分开目录，否则同名 .raw（POS/NEG）会互相覆盖
_other = __file__.replace("test_solve.py", "spectra.py")
check("不同源文件目录不同",
      spectra.default_convert_dir(__file__) != spectra.default_convert_dir(_other),
      True)

# 缓存根目录必须在临时目录下（不能污染用户文档目录）
check("缓存根目录在 temp 下",
      spectra.convert_root().startswith(_tf.gettempdir()), True)

# 进度行解析：msconvert -v 的真实输出格式
check("解析 writing spectra 进度",
      round(spectra._parse_progress_line("writing spectra: 1000/9254")[0], 4),
      round(0.9 * 1000 / 9254, 4))
check("非进度行不算进度",
      spectra._parse_progress_line("format: mzML"), None)

# 错误提炼：banner 里的无关行要被剔掉，只留根因
_msout = ("format: mzML\n  m/z: Compression-None\n"
          "spectrum list filters://n  peakPicking vendor\n"
          "[ReaderFail] don't know how to read X.raw\n"
          "Error processing file X.raw")
_dist = spectra.distill_error(_msout)
check("只留真正说明原因的那行", "ReaderFail" in _dist, True)
check("剔掉启动 banner", "peakPicking vendor" not in _dist, True)
check("剔掉重复的汇总行", "Error processing" not in _dist, True)

# 英文报错要翻成人话（认不出来的原样返回，不能瞎猜）
check("认不出的错误原样返回",
      spectra.explain_error("some weird message"), "some weird message")
check("ReaderFail 给出可操作建议",
      "ProteoWizard" in spectra.explain_error(
          "[ReaderFail] don't know how to read X.raw"), True)

# ── 启动 msconvert 不许弹黑框（2026-12-24 泰哥反馈）──
# 🚨 这个测试守的是什么
# 用户截图里，转换一开始就多出一个标题为「E:\programs\ProteoWizard\
# msconvert.exe」的窗口，里面全黑。原因是 msconvert 是控制台子系统程序，
# 从 GUI 进程启动时 Windows 必须给它一个控制台 —— 就新建了一个窗口；
# 而它的 stdout 被我们接到管道的，控制台收不到字节，所以是空的。
#
# 实测对照（pythonw 当无控制台父进程，跑真实 msconvert）：
#     不加 flag  → 出现窗口 ["E:\programs\ProteoWizard\msconvert.exe"]，9.1s
#     加 flag    → 无窗口，8.6s
#
# 这里只能静态检查（真跑一次转换要 8 秒，不适合塞进常规回归）；
# 动态验证已经在打包版上手工做过一遍。
print()
print("── 启动子进程不弹窗口 ──")

check("Windows 上有 CREATE_NO_WINDOW 常量",
      getattr(spectra, "_CREATE_NO_WINDOW", None) is not None, True)

if sys.platform == "win32":
    check("常量值正确（0x08000000）",
          spectra._CREATE_NO_WINDOW, 0x08000000)

_src_popen = open(os.path.join(os.path.dirname(os.path.abspath(__file__)),
                               "spectra.py"), encoding="utf-8").read()
# 定位 _run_msconvert 里的 Popen 调用，确认它真的带了这个 flag
_m = re.search(r"proc = subprocess\.Popen\((.*?)\n    \)", _src_popen, re.S)
check("_run_msconvert 里能找到 Popen 调用", _m is not None, True)
check("Popen 带了 creationflags",
      "creationflags=" in (_m.group(1) if _m else ""), True)
check("creationflags 用的是 _CREATE_NO_WINDOW",
      "_CREATE_NO_WINDOW" in (_m.group(1) if _m else ""), True)


print()
print("=" * 78)
print(f"结果：{PASS} 通过 / {FAIL} 失败")
print("=" * 78)
sys.exit(0 if FAIL == 0 else 1)
