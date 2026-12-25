"""补充：样品峰值 vs 空白峰值，判断样品里有没有"额外的强信号"。

核心思路：如果样品峰值 <= 空白峰值的某个倍数，说明样品里
这个 m/z 的信号**全部可以由背景解释**，没有额外的样品成分。
这种位置不该判 irrelevant（"背景没波及"），因为背景明明波及了。
"""
import os, tempfile
import pollution as P
import spectra

BLANK = os.path.join(tempfile.gettempdir(),
         "MolPredict_convert", "Blk_01_POS_15541e12060b94f5", "Blk_01_POS.mzML")
SAMPLE = os.path.join(tempfile.gettempdir(),
          "MolPredict_convert", "SR_1_POS_87a201d13fbcd5a6", "SR_1_POS.mzML")

CASES = [113.1076, 157.1339, 87.0555, 115.1232, 89.0711, 97.0762]
# 加上已知正确的对照
KNOWN = [72.0809, 118.0865, 86.0966, 100.0759, 111.0919]


def head_tail(eic, frac=0.10):
    """首尾各自的强度中位，分开报。"""
    pts = eic.get("points") or []
    if len(pts) < 20:
        return 0.0, 0.0
    import numpy as np
    inten = np.array([p[1] for p in pts], dtype=float)
    k = max(3, int(len(inten) * frac))
    return float(np.median(inten[:k])), float(np.median(inten[-k:]))


print(f"{'m/z':>10}{'状态':<12}{'样品峰':>10}{'空白峰':>10}{'样/空':>7}"
      f"{'样品首':>10}{'样品尾':>10}{'中位':>7}{'detect':>7}{'edge_f':>7}"
      f"{'w50':>7}  {'判定'}")
print("=" * 116)

for label, cases in (("可疑 irrelevant", CASES), ("已知正确", KNOWN)):
    print(f"\n--- {label} ---")
    for mz in cases:
        e_s = spectra.extract_eic(SAMPLE, mz, tol_da=0.0007)
        e_b = spectra.extract_eic(BLANK, mz, tol_da=0.0007)
        j_s = P.judge(e_s)
        j_b = P.judge(e_b)
        cmp = P.compare_blank(e_s, e_b, j_s, j_b)
        ss = j_s.get("shape") or {}
        bs = j_b.get("shape") or {}
        si, bi = ss.get("imax", 0), bs.get("imax", 0)
        h, t = head_tail(e_s)
        print(f"{mz:10.4f}{cmp['state']:<12}{si:>10.1e}{bi:>10.1e}"
              f"{(si/bi if bi else 0):>7.2f}{h:>10.1e}{t:>10.1e}"
              f"{ss.get('med_ratio', 0):>7.3f}"
              f"{ss.get('detect_rate', 0)*100:6.0f}%"
              f"{ss.get('edge_frac', 0):>7.3f}"
              f"{ss.get('w50_frac', 0):>7.3f}  {j_s['verdict']}")
