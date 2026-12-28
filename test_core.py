"""算法核心验证：用真实标准品的已知值做回归测试。

每个用例的答案都是确定的（分子式、质量、同位素比可查手册或理论计算）。
跑法：python test_core.py
"""

import sys
import io
sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding="utf-8")

import core

PASS, FAIL = 0, 0


def check(name, got, expected, tol=None, fmt="{:.6f}"):
    global PASS, FAIL
    ok = False
    if isinstance(expected, float) and tol is not None:
        ok = abs(got - expected) <= tol
    else:
        ok = got == expected
    if ok:
        PASS += 1
        print(f"  [OK]   {name:42s} {got if not isinstance(got, float) else fmt.format(got)}")
    else:
        FAIL += 1
        print(f"  [FAIL] {name:42s} got={got}  expected={expected}")


print("=" * 78)
print("1. 分子式解析与单同位素质量")
print("=" * 78)

cases = [
    ("C6H13NO2", "亮氨酸 Leucine", 131.09462866),
    ("C8H10N4O2", "咖啡因 Caffeine", 194.08037558),
    ("C6H12O6", "葡萄糖 Glucose", 180.06338812),
    ("C3H7NO2", "丙氨酸 Alanine", 89.04767847),
    ("C5H9NO4", "谷氨酸 Glutamate", 147.05315778),
    ("C9H8O4", "阿司匹林 Aspirin", 180.04225874),
    ("C16H18N2O4S", "青霉素G Penicillin G", 334.09872828),
    ("C10H16N5O13P3", "ATP", 506.99573979),
]
for formula, name, expected in cases:
    comp = core.parse_formula(formula)
    check(f"{name} {formula}", core.monoisotopic_mass(comp), expected, tol=1e-5)


print()
print("=" * 78)
print("2. RDBE 计算")
print("=" * 78)
rdbe_cases = [
    ("C6H13NO2", 1.0),    # 亮氨酸，1 个羧基 C=O
    ("C8H10N4O2", 6.0),   # 咖啡因
    ("C6H12O6", 1.0),     # 葡萄糖，开链 1 个 C=O
    ("C9H8O4", 6.0),      # 阿司匹林，苯环4 + 2个C=O
    ("C10H8", 7.0),       # 萘：2环+5双键
    # ── 含磷：2026-12-23 修了「P 不计入」的 bug 后必须锁住 ──────────
    # 五价磷按 +0.5 计（等价于多一个 N）。不这么算的话 RDBE 出 .5 小数，
    # _pass_rules 判非整数 → 所有磷脂被直接剔除，一个都进不了候选。
    # 当时的复现方式是查 PC 34:1 的理论 m/z 760.5851，结果查不到
    # （2026-12-28 补注：那个 m/z 在 QC-1_POS 里本来就不存在，
    #  实测峰是 760.5797，差 7.1 ppm —— 但 RDBE 这个 bug 本身是真的，
    #  下面这几条 RDBE 断言才是真正的守卫）。
    ("C42H82NO8P", 3.0),  # PC 34:1：2 个酯 C=O + 1 个 P=O
    ("C40H80NO8P", 2.0),  # PC 32:0
    ("C41H78NO8P", 4.0),  # PE 36:2：2 个酯 C=O + 1 个 P=O + 1 个 C=C
    ("C39H79N2O6P", 2.0), # SM 34:1
    ("C10H16N5O13P3", 7.0),   # ATP：腺嘌呤 4 + 核糖环 1 + 2 个 P=O（第三个 P
                              # 是酸酐/酯键，不形成新的双键）= 7
]
for formula, expected in rdbe_cases:
    got = core.rdbe(core.parse_formula(formula))
    check(f"RDBE {formula}", got, expected, tol=1e-9, fmt="{:.1f}")

# 含磷分子式的 RDBE 必须是整数，否则会被 _pass_rules 判死
print("\n   含磷分子式的 RDBE 必须落在整数上（否则候选会被误杀）")
for f in ("C42H82NO8P", "C40H80NO8P", "C41H78NO8P",
          "C39H79N2O6P", "C10H16N5O13P3"):
    d = core.rdbe(core.parse_formula(f))
    frac = abs(d - round(d))
    check(f"{f} RDBE={d:.1f} 是整数", frac, 0.0, tol=1e-9, fmt="{:.3f}")


print()
print("=" * 78)
print("3. 加合离子换算")
print("=" * 78)
comp = core.parse_formula("C6H13NO2")
m = core.monoisotopic_mass(comp)
for adduct in ["[M+H]+", "[M+Na]+", "[M+NH4]+", "[M+K]+", "[M-H]-", "[M+FA-H]-"]:
    mz = core.ion_mz(m, adduct)
    back = core.neutral_mass(mz, adduct)
    check(f"{adduct} m/z={mz:.4f} 往返", back, m, tol=1e-9)

# ⚠️ 2026-12-22 补：多电荷必须跟【手算理论值】核对，不能只做往返测试。
# 往返测试是自洽检查 —— 公式写错两边一起错，照样通过。
# 实际踩过：ADDUCTS["[M+2H]2+"] 存成了 (2*H)/2，导致葡萄糖 [M+2H]2+
# 算成 90.5353，真值 91.0390，差 0.5036 Da。往返测试完全没发现。
print()
print("  多电荷加合物 vs 手算理论值（葡萄糖 C6H12O6，M=180.06339）：")
gm = core.monoisotopic_mass(core.parse_formula("C6H12O6"))
MULTI = {
    "[M+H]+":    gm + 1.00727646,
    "[M+2H]2+": (gm + 2 * 1.00727646) / 2,
    "[M+3H]3+": (gm + 3 * 1.00727646) / 3,
    "[M+Na]+":   gm + 22.98922070,
}
for ad, theo in MULTI.items():
    got = core.ion_mz(gm, ad)
    check(f"{ad} m/z={got:.5f} (理论 {theo:.5f})", got, theo, tol=1e-6)
    back = core.neutral_mass(got, ad)
    check(f"{ad} 反算回中性质量", back, gm, tol=1e-6)

print()
print("  已知参考值核对（亮氨酸 C6H13NO2，M=131.09463）：")
print(f"    [M+H]+  理论 m/z = {core.ion_mz(m, '[M+H]+'):.5f}   (文献 132.1019)")
print(f"    [M-H]-  理论 m/z = {core.ion_mz(m, '[M-H]-'):.5f}   (文献 130.0874)")
print(f"    [M+Na]+ 理论 m/z = {core.ion_mz(m, '[M+Na]+'):.5f}   (文献 154.0835)")


print()
print("=" * 78)
print("4. 同位素分布（这是最容易错的地方）")
print("=" * 78)

# C6H13NO2: 6C(6×1.07%=6.42) + 13H(0.013) + N(0.36) + 2O(0.08) ≈ 7.08%（已用精确多项式独立验算）
r = core.isotope_ratios(core.parse_formula("C6H13NO2"))
print(f"  C6H13NO2   M+1 = {r['M+1']:.2f}%   (理论 7.08%)")
print(f"             M+2 = {r['M+2']:.2f}%   (理论 0.63%)")
check("亮氨酸 M+1 在 6.9-7.2 之间", 6.9 <= r["M+1"] <= 7.2, True)

# 咖啡因 C8H10N4O2：8C(8.56) + 4N(1.44) + H/O 贡献 ≈ 10.31%
r = core.isotope_ratios(core.parse_formula("C8H10N4O2"))
print(f"  C8H10N4O2  M+1 = {r['M+1']:.2f}%   (理论 10.31%)")
check("咖啡因 M+1 在 10.1-10.5 之间", 10.1 <= r["M+1"] <= 10.5, True)

# 含硫：S 的 M+2 是 4.25%，非常特征
r = core.isotope_ratios(core.parse_formula("C2H6OS"))   # DMSO
print(f"  C2H6OS     M+2 = {r['M+2']:.2f}%   (含1个S，理论约 4.4%)")
check("DMSO M+2 在 4.0-5.0 之间", 4.0 <= r["M+2"] <= 5.0, True)

# 含氯：M+2 约 32%
r = core.isotope_ratios(core.parse_formula("C2H5Cl"))   # 氯乙烷
print(f"  C2H5Cl     M+2 = {r['M+2']:.2f}%   (含1个Cl，理论约 32%)")
check("氯乙烷 M+2 在 30-34 之间", 30 <= r["M+2"] <= 34, True)

# 只有一个碳：M+1 应约 1.07%
r = core.isotope_ratios(core.parse_formula("CH4"))
print(f"  CH4        M+1 = {r['M+1']:.2f}%   (理论约 1.1%)")
check("甲烷 M+1 在 1.0-1.2 之间", 1.0 <= r["M+1"] <= 1.2, True)


print()
print("=" * 78)
print("5. 分子式枚举：能否找回已知答案")
print("=" * 78)

enum_cases = [
    # (中性质量, 期望分子式, 说明)
    (131.09462866, "C6H13NO2", "亮氨酸，5ppm 内应能找回"),
    (147.05315778, "C5H9NO4", "谷氨酸"),
    (180.06338812, "C6H12O6", "葡萄糖"),
    (194.08037558, "C8H10N4O2", "咖啡因"),
]
for mass, expected, note in enum_cases:
    cands = core.enumerate_formulas(mass, ppm=5.0)
    top = [c["formula"] for c in cands[:5]]
    found = any(c["formula"] == expected for c in cands)
    rank = next((i + 1 for i, c in enumerate(cands) if c["formula"] == expected), None)
    check(f"{note} -> {expected}", found, True)
    print(f"         候选数={len(cands):3d}  正确答案排名={rank}  Top5={top}")


print()
print("=" * 78)
print("6. 有同位素 vs 无同位素的排序对比（核心价值验证）")
print("=" * 78)

# 用亮氨酸的真实同位素比，看能不能把 C6H13NO2 顶到第一
target_mass = 131.09462866
cands = core.enumerate_formulas(target_mass, ppm=5.0)
print(f"  亮氨酸 m/z 132.1019 [M+H]+  ->  中性质量 {target_mass:.5f}")
print(f"  枚举出 {len(cands)} 个候选分子式")
print()
print("  【只用质量排序】前 6 名：")
for i, c in enumerate(cands[:6], 1):
    print(f"    {i}. {c['formula']:16s} Δppm={c['ppm']:+7.3f}  RDBE={c['rdbe']:5.1f}")

# 亮氨酸的真实同位素比（理论值）
true_iso = core.isotope_ratios(core.parse_formula("C6H13NO2"))
print()
print(f"  【加上同位素 M+1={true_iso['M+1']:.2f}%, M+2={true_iso['M+2']:.2f}% 排序】前 6 名：")
ranked = core.score_candidates(cands, observed_m1=true_iso["M+1"], observed_m2=true_iso["M+2"])
for i, c in enumerate(ranked[:6], 1):
    mark = " ★正确答案" if c["formula"] == "C6H13NO2" else ""
    print(f"    {i}. {c['formula']:16s} Δppm={c['ppm']:+7.3f}  "
          f"理论M+1={c['iso_theory']['M+1']:6.2f}%  置信={c['confidence']*100:5.1f}%{mark}")


print()
print("=" * 78)
print("7. RDBE 拆解（rdbe_breakdown）—— 2026-12-23 新增")
print("=" * 78)

# 🚨 这一组测试守的是**数学恒等式**，不是「结果好看不好看」：
#    ① 每种拆分的 ring + double + 2*triple 必须等于 RDBE
#       —— 拆分枚举一旦写错，列出来的组合加起来对不上，这是硬 bug；
#    ② 上界必须真的挡住所有拆分（不能出现 ring > max_ring）；
#    ③ RDBE=0 必须能正常返回（第一版 `d <= 0` 把己烷/乙醇全判死了）。

_bd_cases = [
    ("C6H14",        0, "己烷，完全饱和"),
    ("C2H6O",        0, "乙醇，饱和含氧"),
    ("C16H32O2",     1, "棕榈酸"),
    ("C9H11NO3",     5, "酪氨酸"),
    ("C27H46O",      5, "胆固醇"),
    ("C6H8O7",       3, "柠檬酸"),
    ("C42H82NO8P",   3, "PC 34:1（P 按五价）"),
    ("C10H16N5O13P3", 7, "ATP"),
]
for f, exp_d, label in _bd_cases:
    b = core.rdbe_breakdown(core.parse_formula(f))
    check(f"{f} RDBE", b["rdbe"], float(exp_d), tol=1e-6, fmt="{:.1f}")

    # ① 每个拆分加起来必须正好等于 RDBE
    bad_sum = [sp for sp in b["splits"]
               if sp["ring"] + sp["double"] + 2 * sp["triple"] != exp_d]
    check(f"{f} 拆分求和自洽", len(bad_sum), 0)

    # ② 上界必须挡住（拆分数 > 0 时才有意义）
    over_ring = [sp for sp in b["splits"] if sp["ring"] > b["max_ring"]]
    over_tb = [sp for sp in b["splits"] if sp["triple"] > b["max_tb"]]
    check(f"{f} 环数不越界", len(over_ring), 0)
    check(f"{f} 三键不越界", len(over_tb), 0)

    # ③ 拆分不能有负数
    neg = [sp for sp in b["splits"]
           if min(sp["ring"], sp["double"], sp["triple"]) < 0]
    check(f"{f} 无负值拆分", len(neg), 0)

# 上界本身要符合化学预期
_b = core.rdbe_breakdown(core.parse_formula("C16H32O2"))
check("棕榈酸 苯环上界=0", _b["max_benzene"], 0)
check("棕榈酸 三键上界=0", _b["max_tb"], 0)
check("棕榈酸 环上界=1", _b["max_ring"], 1)
_b = core.rdbe_breakdown(core.parse_formula("C9H11NO3"))
check("酪氨酸 苯环上界=1", _b["max_benzene"], 1)
_b = core.rdbe_breakdown(core.parse_formula("C6H14"))
check("己烷 RDBE 是整数（0 合法）", _b["integer"], True)
check("己烷 拆分数=1（只有全饱和）", len(_b["splits"]), 1)

# 氘代物：D 必须当 H 算，否则 RDBE 多出 0.5
check("C16H31DO2 的 RDBE（D 计入 H）",
      core.rdbe(core.parse_formula("C16H31DO2")), 1.0, tol=1e-6, fmt="{:.1f}")
check("C16H31DO2 仍是非负整数",
      core.rdbe_breakdown(core.parse_formula("C16H31DO2"))["integer"], True)


print()
print("=" * 78)
print(f"结果：{PASS} 通过 / {FAIL} 失败")
print("=" * 78)
sys.exit(1 if FAIL else 0)
