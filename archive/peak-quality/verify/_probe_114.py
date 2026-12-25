"""查 114.0664 —— shape confirm 但样品首尾只有 0.2%。"""
import os, tempfile
import numpy as np
import pollution as P
import spectra

BLANK = os.path.join(tempfile.gettempdir(),
         "MolPredict_convert", "Blk_01_POS_15541e12060b94f5", "Blk_01_POS.mzML")
SAMPLE = os.path.join(tempfile.gettempdir(),
          "MolPredict_convert", "SR_1_POS_87a201d13fbcd5a6", "SR_1_POS.mzML")


def bars(eic, width=52):
    pts = eic.get("points") or []
    if not pts:
        return "(无信号)"
    lo = min(p[0] for p in pts)
    hi = max(p[0] for p in pts)
    imax = max(p[1] for p in pts) or 1.0
    bins = [0.0] * width
    for rt, inten in pts:
        k = min(width - 1, int((rt - lo) / max(hi - lo, 1e-9) * (width - 1)))
        bins[k] = max(bins[k], inten)
    chars = " ▁▂▃▄▅▆▇█"
    return "[" + "".join(chars[min(8, int(v / imax * 8 + 0.5))]
                         for v in bins) + "]"


for mz in [114.0664, 104.1072]:
    e_s = spectra.extract_eic(SAMPLE, mz, tol_da=0.0007)
    e_b = spectra.extract_eic(BLANK, mz, tol_da=0.0007)
    j_s = P.judge(e_s)
    j_b = P.judge(e_b)
    cmp = P.compare_blank(e_s, e_b, j_s, j_b)
    print(f"\n{'='*100}\nm/z {mz:.4f}  state={cmp['state']} via={cmp.get('confirm_via')}")
    for tag, j, e in (("样品", j_s, e_s), ("空白", j_b, e_b)):
        sh = j.get("shape") or {}
        ok, why = P._looks_full_rt(sh)
        inten = np.array([p[1] for p in e["points"]], dtype=float)
        n = len(inten)
        print(f"{tag}: verdict={j['verdict']} full_rt={j.get('full_rt')} "
              f"({why or '不过'})")
        print(f"   det={sh.get('detect_rate',0)*100:.0f}% edge_lvl={sh.get('edge_level',0):.2e} "
              f"edge_frac={sh.get('edge_frac',0):.4f} med={sh.get('med_ratio',0):.4f} "
              f"w50={sh.get('w50_frac',0):.4f} imax={sh.get('imax',0):.2e}")
        print(f"   {bars(e)}")
        # 首尾实际值
        k = max(3, int(n * 0.10))
        print(f"   首 10% 中位={np.median(inten[:k]):.2e}  尾 10% 中位={np.median(inten[-k:]):.2e}"
              f"  全中位={np.median(inten):.2e}  最大={inten.max():.2e}")
