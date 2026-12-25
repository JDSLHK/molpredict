"""拆解 _verify_bg.py 报出的 6 个 irrelevant 可疑项。

目的：区分「判定错了」和「检查规则过严」。
对每个 m/z 打印：
  - 样品 / 空白的完整 shape 数值
  - 字符画强度包络（人眼一看就知道是不是贯穿）
  - 走 _looks_full_rt 的哪条路、为什么没过
"""
import os, tempfile
import pollution as P
import spectra

BLANK = os.path.join(tempfile.gettempdir(),
         "MolPredict_convert", "Blk_01_POS_15541e12060b94f5", "Blk_01_POS.mzML")
SAMPLE = os.path.join(tempfile.gettempdir(),
          "MolPredict_convert", "SR_1_POS_87a201d13fbcd5a6", "SR_1_POS.mzML")

CASES = [113.1076, 157.1339, 87.0555, 115.1232, 89.0711, 97.0762]


def bars(eic, width=46):
    """把 EIC 画成一行字符强度包络。"""
    pts = eic.get("points") or []
    if not pts:
        return "(无信号)"
    lo = min(p[0] for p in pts)
    hi = max(p[0] for p in pts)
    if hi <= lo:
        return "(单点)"
    imax = max(p[1] for p in pts) or 1.0
    bins = [0.0] * width
    for rt, inten in pts:
        k = int((rt - lo) / (hi - lo) * (width - 1))
        if inten > bins[k]:
            bins[k] = inten
    chars = " ▁▂▃▄▅▆▇█"
    out = []
    for v in bins:
        f = v / imax
        out.append(chars[min(8, int(f * 8 + 0.5))])
    return "[" + "".join(out) + "]"


print(f"{'m/z':>10}  {'侧':<6}{'判定':<9}{'贯穿':<7}"
      f"{'detect':>8}{'edge_frac':>10}{'med':>7}{'w50':>7}"
      f"{'imax':>10}{'edge_lvl':>10}  依据")
print("=" * 128)

for mz in CASES:
    e_s = spectra.extract_eic(SAMPLE, mz, tol_da=0.0007)
    e_b = spectra.extract_eic(BLANK, mz, tol_da=0.0007)
    j_s = P.judge(e_s)
    j_b = P.judge(e_b)
    cmp = P.compare_blank(e_s, e_b, j_s, j_b)

    print(f"\nm/z {mz:.4f}   状态={cmp['state']}   "
          f"样品判定={j_s['verdict']}  空白判定={j_b['verdict']}")
    for tag, j, e in (("样品", j_s, e_s), ("空白", j_b, e_b)):
        sh = j.get("shape") or {}
        ok, why = P._looks_full_rt(sh)
        print(f"{'':>10}  {tag:<6}{j['verdict']:<9}"
              f"{str(j.get('full_rt')):<7}"
              f"{sh.get('detect_rate', 0)*100:7.0f}%"
              f"{sh.get('edge_frac', 0):>10.3f}"
              f"{sh.get('med_ratio', 0):>7.3f}"
              f"{sh.get('w50_frac', 0):>7.3f}"
              f"{sh.get('imax', 0):>10.1e}"
              f"{sh.get('edge_level', 0):>10.1e}  "
              f"{why or '不过'}")
        print(f"{'':>10}  {tag:<6}{bars(e)}")

    # 空白里这个 m/z 的真实检出情况（不受 shape 的 edge 定义影响）
    print()
