"""扩大验证：从空白大量取样，检查 confirm/irrelevant/under_peak 的分界。

上一次只取 16 个（min_frac=0.70, min_int=1e5）。这次把池子放大：
  - min_frac 降到 0.55（更多边缘候选）
  - min_int 降到 3e4（更弱的背景）
  - 取前 120 个

重点看两件事：
  ① irrelevant 还剩不剩，值不值得保留这个状态
  ② confirm(via=level) 的样/空 是否都在 3 倍以下，有没有贴着 3.0 的
     —— 贴着说明阈值敏感，用户换数据就可能翻面
"""
import os, tempfile
import sys
from collections import Counter, defaultdict

import pollution as P
import spectra

BLANK = os.path.join(tempfile.gettempdir(),
         "MolPredict_convert", "Blk_01_POS_15541e12060b94f5", "Blk_01_POS.mzML")
SAMPLE = os.path.join(tempfile.gettempdir(),
          "MolPredict_convert", "SR_1_POS_87a201d13fbcd5a6", "SR_1_POS.mzML")


def persistent(path, min_frac=0.55, min_int=3e4):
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


print("从空白里找贯穿型 m/z（>= 55% 扫描、>= 3e4）…")
pers, nb = persistent(BLANK)
print(f"  空白 {nb} 张扫描，{len(pers)} 个候选")
print()

rows = []
for k, (mz, c, pk) in enumerate(pers[:120]):
    e_s = spectra.extract_eic(SAMPLE, mz, tol_da=0.0007)
    e_b = spectra.extract_eic(BLANK, mz, tol_da=0.0007)
    j_s = P.judge(e_s)
    j_b = P.judge(e_b)
    cmp = P.compare_blank(e_s, e_b, j_s, j_b)
    ss = j_s.get("shape") or {}
    bs = j_b.get("shape") or {}
    si, bi = ss.get("imax", 0), bs.get("imax", 0)
    rows.append({
        "mz": mz, "state": cmp["state"], "via": cmp.get("confirm_via") or "",
        "sv": j_s["verdict"], "s_full": j_s.get("full_rt"),
        "b_full": j_b.get("full_rt"),
        "s_imax": si, "b_imax": bi, "ratio": (si / bi if bi else 0.0),
        "s_med": ss.get("med_ratio", 0), "s_edge": ss.get("edge_frac", 0),
        "s_w50": ss.get("w50_frac", 0), "b_det": bs.get("detect_rate", 0),
        "s_det": ss.get("detect_rate", 0),
    })
    if (k + 1) % 20 == 0:
        print(f"  …{k+1}/{min(120, len(pers))}", file=sys.stderr)

print("=" * 104)
c = Counter(r["state"] for r in rows)
cv = Counter(r["via"] for r in rows if r["state"] == "confirm")
print(f"扫了 {len(rows)} 个 m/z")
print("状态分布：", dict(c))
print("confirm 来源：", dict(cv))
print()

for st in ("confirm", "under_peak", "irrelevant", "no_info", "overturn",
           "incomparable"):
    grp = [r for r in rows if r["state"] == st]
    if not grp:
        print(f"\n【{st}】0 个")
        continue
    print(f"\n【{st}】{len(grp)} 个    样/空 范围 "
          f"{min(r['ratio'] for r in grp):.2f} ~ "
          f"{max(r['ratio'] for r in grp):.2f}")
    for r in sorted(grp, key=lambda x: -x["ratio"])[:8]:
        print(f"  {r['mz']:10.4f} via={r['via'] or '-':<6} "
              f"样/空={r['ratio']:>7.2f}  样峰={r['s_imax']:>9.1e} "
              f"空峰={r['b_imax']:>9.1e}  样判={r['sv']:<8} "
              f"det={r['s_det']*100:3.0f}% med={r['s_med']:.3f} "
              f"w50={r['s_w50']:.3f}")

# ── 阈值敏感度：贴着 3.0 的有多少 ─────────────────────────────
print()
print("=" * 104)
print("阈值敏感度（_SAME_AS_BLANK_RATIO = 3.0）")
print("=" * 104)
near = [r for r in rows if 2.0 <= r["ratio"] <= 4.5]
if near:
    print(f"  样/空 落在 2.0~4.5 的有 {len(near)} 个：")
    for r in sorted(near, key=lambda x: x["ratio"]):
        print(f"  {r['mz']:10.4f} 样/空={r['ratio']:>6.2f} → {r['state']}"
              f" (via={r['via'] or '-'})")
else:
    print("  没有落在 2.0~4.5 的 —— 分界不在敏感区，阈值取 3.0 很稳")

# ── 合理性检查 ──────────────────────────────────────────────
print()
print("=" * 104)
print("合理性检查")
print("=" * 104)
fails = []
for r in rows:
    if r["state"] == "confirm" and r["via"] == "level":
        if r["ratio"] > 3.2:
            fails.append((r, f"via=level 但样/空={r['ratio']:.2f} > 3.2"))
    if r["state"] == "irrelevant" and r["b_imax"] > 0:
        if r["ratio"] <= 3.0:
            fails.append((r, f"irrelevant 但样/空只有 {r['ratio']:.2f}"))
    if r["state"] == "under_peak":
        if not (r["s_med"] < 0.15 and r["s_edge"] < 0.10 and r["s_w50"] < 0.15):
            fails.append((r, "under_peak 但样品形态不像集中真峰"))
    if r["state"] == "confirm" and r["via"] == "shape":
        if r["s_edge"] < 0.05:
            fails.append((r, f"shape confirm 但样品首尾只有 {r['s_edge']*100:.1f}%"))

if fails:
    for r, why in fails:
        print(f"  {r['mz']:10.4f}  {why}")
    print(f"\n  合计 {len(fails)} 个可疑")
else:
    print("  没有发现不合理的组合")
