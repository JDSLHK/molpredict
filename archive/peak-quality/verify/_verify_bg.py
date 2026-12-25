"""只看真正有背景的位置：空白里贯穿全程的 m/z，逐项核对结论。

上一版 240 个 m/z 里 95% 是 no_info，等于大部分没验到 ——
因为随机取样大多落在正常色谱峰上（窄、只在中间一段）。
真正要验的是「空白里贯穿」的那些位置：confirm / under_peak /
irrelevant 三种结论都只在这种情况下才会出现。
"""
import tempfile
import os
import sys
from collections import Counter, defaultdict

import pollution as P
import spectra

BLANK = os.path.join(tempfile.gettempdir(),
         "MolPredict_convert", "Blk_01_POS_15541e12060b94f5", "Blk_01_POS.mzML")
SAMPLE = os.path.join(tempfile.gettempdir(),
          "MolPredict_convert", "SR_1_POS_87a201d13fbcd5a6", "SR_1_POS.mzML")


def persistent(path, min_frac=0.70, min_int=1e5):
    """在大部分扫描里都出现的 m/z —— 空白里的背景候选。"""
    counts = defaultdict(int)
    peak = defaultdict(float)
    n = 0
    for scan, rt, mzs, intens in spectra.load_spectra(path, ms_level=1):
        n += 1
        seen = set()
        for mz, inten in zip(mzs, intens):
            mz = round(float(mz), 4)
            if inten >= min_int:
                seen.add(mz)
                if inten > peak[mz]:
                    peak[mz] = float(inten)
        for mz in seen:
            counts[mz] += 1

    thr = int(n * min_frac)
    out = [(mz, c, peak[mz]) for mz, c in counts.items() if c >= thr]

    # 同位素簇合并
    out.sort(key=lambda x: x[0])
    merged = []
    i = 0
    while i < len(out):
        j = i + 1
        best = out[i]
        while j < len(out) and out[j][0] - out[j - 1][0] <= 0.02:
            if out[j][2] > best[2]:
                best = out[j]
            j += 1
        merged.append(best)
        i = j
    merged.sort(key=lambda x: -x[2])
    return merged, n


print("从空白里找贯穿型 m/z（>= 70% 扫描有信号）…")
pers, nb = persistent(BLANK)
print(f"  空白 {nb} 张扫描，{len(pers)} 个贯穿型 m/z")
print()

rows = []
for mz, c, pk in pers[:60]:
    e_s = spectra.extract_eic(SAMPLE, mz, tol_da=0.0007)
    e_b = spectra.extract_eic(BLANK, mz, tol_da=0.0007)
    j_s = P.judge(e_s)
    j_b = P.judge(e_b)
    cmp = P.compare_blank(e_s, e_b, j_s, j_b)
    ss = j_s.get("shape") or {}
    bs = j_b.get("shape") or {}
    rows.append({
        "mz": mz, "state": cmp["state"],
        "sv": j_s["verdict"], "bv": j_b["verdict"],
        "s_full": j_s.get("full_rt"), "b_full": j_b.get("full_rt"),
        "s_imax": ss.get("imax", 0), "b_imax": bs.get("imax", 0),
        "s_med": ss.get("med_ratio", 0), "s_edge": ss.get("edge_frac", 0),
        "s_w50": ss.get("w50_frac", 0), "b_det": bs.get("detect_rate", 0),
        "s_det": ss.get("detect_rate", 0), "b_edge": bs.get("edge_frac", 0),
    })

print("=" * 96)
print(f"{'m/z':>10}{'状态':<13}{'样判':<8}{'空判':<8}"
      f"{'样品峰':>10}{'空白峰':>10}{'样品中位':>9}{'样品首尾':>9}"
      f"{'空命中':>7}")
print("-" * 96)
for r in rows:
    print(f"{r['mz']:10.4f}{r['state']:<13}{r['sv']:<8}{r['bv']:<8}"
          f"{r['s_imax']:>10.1e}{r['b_imax']:>10.1e}"
          f"{r['s_med']:>9.3f}{r['s_edge']:>9.3f}"
          f"{r['b_det']*100:>6.0f}%")

print()
print("=" * 96)
c = Counter(r["state"] for r in rows)
print("状态分布：", dict(c))

# 逐状态检查合理性
print()
print("=" * 96)
print("逐状态合理性检查")
print("=" * 96)

fails = []

for r in rows:
    st = r["state"]
    if st == "confirm":
        # 两边都贯穿 —— 样品首尾也应该是可观的
        if r["s_edge"] < 0.05:
            fails.append((r, "confirm 但样品首尾只有峰值的 "
                          f"{r['s_edge']*100:.1f}%"))
    elif st == "under_peak":
        if not (r["s_med"] < 0.15 and r["s_edge"] < 0.10 and r["s_w50"] < 0.15):
            fails.append((r, "under_peak 但样品形态不像集中真峰"))
    elif st == "irrelevant":
        # 🚨 检查规则改过（2026-12-25）
        # -------------------------
        # 原来写「样品里有信号就报可疑」，结果 6 个正常情形全被报出来。
        # irrelevant 现在的含义已经收窄：样品峰值明显超过空白（>3 倍）、
        # 但形态不像集中单峰。所以真正可疑的只剩一种 —— 样品峰值
        # 没有明显超过空白，却被判成「背景没波及」。
        if r["b_imax"] > 0 and r["s_imax"] <= r["b_imax"] * 3.0:
            fails.append((r, "irrelevant 但样品峰值只有空白的 "
                          f"{r['s_imax'] / r['b_imax'] * 100:.0f}% —— "
                          f"背景没盖住它的说法站不住"))
    elif st == "no_info":
        # no_info 要求两边都不是贯穿型
        if r["s_full"] and r["b_full"]:
            fails.append((r, "no_info 但两边都 full_rt"))

if fails:
    for r, why in fails[:20]:
        print(f"  {r['mz']:10.4f}  {why}")
    print(f"\n  合计 {len(fails)} 个可疑")
else:
    print("  没有发现不合理的组合")
