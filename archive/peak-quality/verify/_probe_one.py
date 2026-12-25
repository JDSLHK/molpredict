"""拆开看一个大峰：631.8041 到底为什么判 pass，空白比对为什么 no_info。

打印完整 diagnose 结果（含 shape 各指标），不靠猜。
"""
import tempfile
import json
import os

import pollution as P
import spectra

BLANK = os.path.join(tempfile.gettempdir(),
         "MolPredict_convert", "Blk_01_POS_15541e12060b94f5", "Blk_01_POS.mzML")
SAMPLE = os.path.join(tempfile.gettempdir(),
          "MolPredict_convert", "SR_1_POS_87a201d13fbcd5a6", "SR_1_POS.mzML")

MZ = 631.8041

print("=" * 78)
print(f"样品 {MZ}")
print("=" * 78)
e_s = spectra.extract_eic(SAMPLE, MZ, tol_da=0.0007)
print(f"  n_hit={e_s['n_hit']}  n_scans={e_s['n_scans']}  "
      f"rt={e_s['rt_min']:.2f}–{e_s['rt_max']:.2f}  "
      f"imax={e_s['int_max']:.2e}  rt@max={e_s['rt_at_max']:.2f}")
sh_s = P.eic_shape(e_s)
if sh_s:
    for k in ("med_ratio", "above10", "detect_rate", "rt_frac",
              "peak_pos", "w50", "w50_frac", "edge_frac", "edge_level",
              "imax"):
        print(f"  {k:12s} = {sh_s[k]:.4g}")
else:
    print("  shape 为空！")

print()
print("=" * 78)
print(f"空白 {MZ}")
print("=" * 78)
e_b = spectra.extract_eic(BLANK, MZ, tol_da=0.0007)
print(f"  n_hit={e_b['n_hit']}  n_scans={e_b['n_scans']}  "
      f"rt={e_b['rt_min']:.2f}–{e_b['rt_max']:.2f}  "
      f"imax={e_b['int_max']:.2e}  rt@max={e_b['rt_at_max']:.2f}")
sh_b = P.eic_shape(e_b)
if sh_b:
    for k in ("med_ratio", "above10", "detect_rate", "rt_frac",
              "peak_pos", "w50", "w50_frac", "edge_frac", "edge_level",
              "imax"):
        print(f"  {k:12s} = {sh_b[k]:.4g}")
else:
    print("  shape 为空！")

print()
print("=" * 78)
print("judge 各自结论")
print("=" * 78)
j_s = P.judge(e_s)
j_b = P.judge(e_b)
print(f"  样品: verdict={j_s['verdict']} score={j_s['score']:.1f} "
      f"full_rt={j_s['full_rt']}")
print(f"  空白: verdict={j_b['verdict']} score={j_b['score']:.1f} "
      f"full_rt={j_b['full_rt']}")

print()
print("=" * 78)
print("compare_blank")
print("=" * 78)
cmp = P.compare_blank(e_s, e_b, j_s, j_b)
print(json.dumps({k: v for k, v in cmp.items() if k != "compat"},
                 ensure_ascii=False, indent=2, default=str))
