"""扩大验证：同批数据上跑几百个 m/z，统计四种状态各判了多少、判得对不对。

三个样本不够 —— 三个恰好都能讲通，不代表整套逻辑成立。
这一步的目的是找出**反常组合**，用代码自动筛，不靠眼睛看。

反常组合的定义（自动检查）：
  A. 判 confirm，但样品侧响应比空白低 10 倍以上
     → 说明背景在样品里被压下去了，可能不是同一个来源
  B. 判 overturn，但空白里其实有可观信号（> 1e6）
     → 「空白里没有」这句话站不住
  C. 判 under_peak，但样品峰宽超过梯度 30%
     → 那不像真峰，像基线抬升
  D. 判 irrelevant，但样品里的 max 强度 > 空白的 max
     → 样品比空白还强却说「跟背景无关」，可疑
"""
import tempfile
import os
import sys
from collections import Counter, defaultdict

import numpy as np

import pollution as P
import spectra

BLANK = os.path.join(tempfile.gettempdir(),
         "MolPredict_convert", "Blk_01_POS_15541e12060b94f5", "Blk_01_POS.mzML")
SAMPLE = os.path.join(tempfile.gettempdir(),
          "MolPredict_convert", "SR_1_POS_87a201d13fbcd5a6", "SR_1_POS.mzML")


def candidate_mz(path, min_int=3e5, gap=0.02, limit=200):
    """从样品和空白各取一批 m/z，合并去重。"""
    from collections import defaultdict as dd
    peaks = dd(float)
    for scan, rt, mzs, intens in spectra.load_spectra(path, ms_level=1):
        for mz, inten in zip(mzs, intens):
            mz = round(float(mz), 4)
            if inten > peaks[mz]:
                peaks[mz] = float(inten)

    items = sorted(((mz, it) for mz, it in peaks.items() if it >= min_int),
                   key=lambda x: x[0])
    out = []
    i = 0
    while i < len(items):
        j = i + 1
        best = items[i]
        while j < len(items) and items[j][0] - items[j - 1][0] <= gap:
            if items[j][1] > best[1]:
                best = items[j]
            j += 1
        out.append(best)
        i = j
    out.sort(key=lambda x: -x[1])
    return [mz for mz, _ in out[:limit]]


print("取样…")
cand_s = candidate_mz(SAMPLE, limit=120)
cand_b = candidate_mz(BLANK, limit=120)
all_mz = sorted(set(cand_s) | set(cand_b))
print(f"  样品 {len(cand_s)} 个 + 空白 {len(cand_b)} 个 → 合并 {len(all_mz)} 个")

rows = []
for k, mz in enumerate(all_mz):
    e_s = spectra.extract_eic(SAMPLE, mz, tol_da=0.0007)
    e_b = spectra.extract_eic(BLANK, mz, tol_da=0.0007)
    j_s = P.judge(e_s)
    j_b = P.judge(e_b)
    cmp = P.compare_blank(e_s, e_b, j_s, j_b)

    ss = j_s.get("shape") or {}
    bs = j_b.get("shape") or {}
    rows.append({
        "mz": mz,
        "state": cmp["state"],
        "sv": j_s["verdict"], "bv": j_b["verdict"],
        "s_full": j_s.get("full_rt"), "b_full": j_b.get("full_rt"),
        "s_imax": ss.get("imax", 0), "b_imax": bs.get("imax", 0),
        "s_med": ss.get("med_ratio", 0), "s_edge": ss.get("edge_frac", 0),
        "s_w50": ss.get("w50_frac", 0), "b_edge": bs.get("edge_frac", 0),
        "s_det": ss.get("detect_rate", 0), "b_det": bs.get("detect_rate", 0),
    })
    if (k + 1) % 40 == 0:
        print(f"  {k+1}/{len(all_mz)}", flush=True)

print()
print("=" * 80)
print("状态分布")
print("=" * 80)
c = Counter(r["state"] for r in rows)
for st, n in c.most_common():
    print(f"  {st:14s} {n:4d}  ({n/len(rows)*100:.0f}%)")
print(f"  合计           {len(rows):4d}")

print()
print("=" * 80)
print("反常组合检查")
print("=" * 80)

bad = 0

# A. confirm 但样品响应远低于空白
sus = [r for r in rows if r["state"] == "confirm"
       and r["s_imax"] > 0 and r["s_imax"] * 10 < r["b_imax"]]
print(f"\nA. confirm 但样品峰值不到空白 1/10：{len(sus)} 个")
for r in sus[:8]:
    print(f"   {r['mz']:10.4f}  样品 {r['s_imax']:.1e} vs 空白 "
          f"{r['b_imax']:.1e}")
bad += len(sus)

# B. overturn 但空白里有可观信号
sus = [r for r in rows if r["state"] == "overturn" and r["b_imax"] > 1e6]
print(f"\nB. overturn 但空白峰值 > 1e6：{len(sus)} 个")
for r in sus[:8]:
    print(f"   {r['mz']:10.4f}  空白峰值 {r['b_imax']:.1e}  "
          f"空白命中 {r['b_det']*100:.0f}%  空白 full={r['b_full']}")
bad += len(sus)

# C. under_peak 但样品峰太宽
sus = [r for r in rows if r["state"] == "under_peak" and r["s_w50"] > 0.30]
print(f"\nC. under_peak 但样品 w50 超过梯度 30%：{len(sus)} 个")
for r in sus[:8]:
    print(f"   {r['mz']:10.4f}  w50={r['s_w50']*100:.0f}%  "
          f"中位比={r['s_med']:.2f}")
bad += len(sus)

# D. irrelevant 但样品比空白强
sus = [r for r in rows if r["state"] == "irrelevant"
       and r["s_imax"] > r["b_imax"]]
print(f"\nD. irrelevant 但样品峰值 > 空白峰值：{len(sus)} 个")
for r in sus[:8]:
    print(f"   {r['mz']:10.4f}  样品 {r['s_imax']:.1e} vs 空白 "
          f"{r['b_imax']:.1e}")

print()
print("=" * 80)
print(f"反常合计 {bad} 个 / {len(rows)} 个（{bad/len(rows)*100:.0f}%）")
print("=" * 80)
