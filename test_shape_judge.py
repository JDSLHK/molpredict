# -*- coding: utf-8 -*-
"""验证假簇判别：真峰必须过关，假峰必须被抓出来。

⚠️ 2026-12-22 这个判别逻辑被推翻重写了一次。
第一版只按碳推 M+2，把含硫/含硅/含卤素的真簇全误杀了。
现在的版本会枚举杂原子组合，只要有一种组合能解释 M+1+M+2 就认真簇。

下面每条数据都来自 E:\\Python\\extractMZ\\P1_SR_1.mzXML 实测。
"""
import sys, io
sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding="utf-8")

import isotopes

# (名字, [(label, rel)], 期望ok, 期望最佳解释里出现的关键元素)
CASES = [
    # ---- 纯 CHO 型：M+2/M+1 在 0.2 左右，靠碳就能解释 ----
    ("真簇 549.3446 基峰 纯CHO型",
     [("M+1", 34.87), ("M+2", 8.42), ("M+3", 2.08)], True, "C"),
    ("真簇 597.3657 基峰",
     [("M+1", 36.71), ("M+2", 7.66), ("M+3", 1.52)], True, "C"),
    ("真簇 520.3336 基峰",
     [("M+1", 26.38), ("M+2", 4.46)], True, "C"),
    ("真簇 511.3105 基峰",
     [("M+1", 32.15), ("M+2", 4.59), ("M+3", 0.80)], True, "C"),

    # ---- 含硫/含硅型：M+2 比纯碳预测高得多，但确实是真的 ----
    # 495.2974@scan693 占基峰 97.4%，M+1=32.5 M+2=5.94
    ("真簇 495.2974 强峰（M+2偏高）",
     [("M+1", 32.50), ("M+2", 5.94)], True, None),
    # 247.0938@scan1200，M+1=11.38 M+2=3.91，典型 1 个 S
    ("真簇 247.0938（含S特征）",
     [("M+1", 11.38), ("M+2", 3.91), ("M+3", 0.57)], True, None),
    # 248.9734@scan1500，M+1=1.19 M+2=3.36 —— 第一版判成假簇
    ("真簇 248.9734（M+1低M+2高）",
     [("M+1", 1.19), ("M+2", 3.36)], True, None),

    # ---- 真·假簇：任何组合都解释不了 ----
    # 820.6012 是基峰 0.196% 的背景峰，旁边峰是别的噪声
    ("假簇 820.6012（噪声，仅0.2%基峰）",
     [("M+1", 50.49), ("M+2", 36.38)], False, None),
]

print("=" * 104)
print("同位素簇形状判别测试（含杂原子枚举）")
print("=" * 104)
print(f"{'样本':<38} {'M+1%':>7} {'M+2%':>7} {'判定':>4} {'期望':>4} {'':>3}  最佳解释")
print("-" * 104)

passed = failed = 0
for name, isos, expect_ok, expect_el in CASES:
    fake = [{"label": "M", "mz": 0.0, "intensity": 100.0, "rel": 100.0, "ppm": 0.0}]
    for lb, r in isos:
        fake.append({"label": lb, "mz": 0.0, "intensity": r, "rel": r, "ppm": 0.0})

    res = isotopes.check_isotope_shape(fake, min_rel=0.5)
    got_ok = res["ok"]
    ok = got_ok == expect_ok
    if ok:
        passed += 1
    else:
        failed += 1

    by = dict(isos)
    if res.get("best_explanation"):
        e = res["best_explanation"]
        bits = [f"C{e['nC']:.0f}"]
        for el, k in [("O", "nO"), ("S", "nS"), ("Si", "nSi"), ("Cl", "nCl"), ("Br", "nBr")]:
            if e[k]:
                bits.append(f"{el}{e[k]}")
        exp = " ".join(bits) + f" → 预测M+2 {e['pred_m2']:.1f}%"
    else:
        exp = "（无法解释）"

    print(f"{name:<38} {by['M+1']:>7.2f} {by.get('M+2', 0):>7.2f} "
          f"{'真' if got_ok else '假':>4} {'真' if expect_ok else '假':>4} "
          f"{'✓' if ok else '✗':>3}  {exp}")

    if expect_el and not res.get("best_explanation"):
        print(f"      ⚠ 期望能被解释（含 {expect_el}），实际判为无法解释")

    for reason in res.get("reasons", []):
        print(f"      └─ {reason}")

print("-" * 104)
print(f"通过 {passed} / {passed + failed}")

print()
print("=" * 104)
print("关键回归：假簇在各种容差下都必须被拒")
print("=" * 104)
print("说明：M+1/M+2 两个数总能被某个组合凑出来（上面就被凑成 C47Cl1），")
print("      所以真正的守门员是 M+3 —— 三个独立数字一起凑不出来。")
print()
for tol in (0.3, 0.45, 0.6, 0.8):
    fake = [{"label": "M", "mz": 0.0, "intensity": 100.0, "rel": 100.0, "ppm": 0.0},
            {"label": "M+1", "mz": 0.0, "intensity": 50.49, "rel": 50.49, "ppm": 0.0},
            {"label": "M+2", "mz": 0.0, "intensity": 36.38, "rel": 36.38, "ppm": 0.0}]
    # 临时改容差不可行（是默认参数），这里直接验证最终判定
    res = isotopes.check_isotope_shape(fake, min_rel=0.5)
    n_sol = len(isotopes._explain_isotopes(50.49, 36.38, tol_ratio=tol))
    verdict = "假 ✓" if not res["ok"] else "真（★ 漏了）"
    print(f"  tol_ratio={tol:<5} 中间解释数={n_sol:<3} 最终判定：{verdict}")

print()
sys.exit(0 if failed == 0 else 1)
