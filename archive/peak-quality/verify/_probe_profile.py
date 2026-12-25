"""逐个确认三个 m/z 的结论合不合理 —— 用不同检查角度交叉验。

判得对不对不能只看状态名，要对照两边数据的实际形态。
"""
import os, tempfile
import pollution as P
import spectra

BLANK = os.path.join(tempfile.gettempdir(),
         "MolPredict_convert", "Blk_01_POS_15541e12060b94f5", "Blk_01_POS.mzML")
SAMPLE = os.path.join(tempfile.gettempdir(),
          "MolPredict_convert", "SR_1_POS_87a201d13fbcd5a6", "SR_1_POS.mzML")

TARGETS = [100.0759, 111.0919, 72.0809]


def profile(path, mz):
    """把 EIC 压成 20 段，看强度在时间上的大致走向。"""
    e = spectra.extract_eic(path, mz, tol_da=0.0007)
    pts = e.get("points") or []
    if not pts:
        return None, e
    rt0 = float(e["rt_min"])
    rt1 = float(e["rt_max"])
    span = max(float(e["rt_span"]), 1e-6)
    bins = [0.0] * 20
    cnt = [0] * 20
    peak = float(e["int_max"])
    for rt, inten in pts:
        i = min(19, int((rt - rt0) / span * 20))
        bins[i] = max(bins[i], float(inten))
        cnt[i] += 1
    return [(b / peak if peak else 0) for b in bins], e


for mz in TARGETS:
    print("=" * 80)
    print(f"m/z {mz}")
    print("=" * 80)

    for lab, path in (("样品", SAMPLE), ("空白", BLANK)):
        prof, e = profile(path, mz)
        if prof is None:
            print(f"  {lab}: 无信号")
            continue
        j = P.judge(e)
        # 用字符画强度包络，一眼能看出是「一个峰」还是「铺满全程」
        bar = "".join(" ▁▂▃▄▅▆▇█"[min(8, int(v * 8))] for v in prof)
        print(f"  {lab} [{bar}]  {j['verdict']:8s}"
              f" full_rt={str(j['full_rt']):5s}"
              f" 峰位={j['shape']['peak_pos']:.2f}")
        print(f"       峰值 {float(e['int_max']):.2e}  "
              f"两端 {j['shape']['edge_level']:.2e}  "
              f"首尾比 {j['shape']['edge_frac']:.3f}  "
              f"命中 {e['n_hit']}/{e['n_scans']}")

    cmp = P.compare_blank(
        spectra.extract_eic(SAMPLE, mz, tol_da=0.0007),
        spectra.extract_eic(BLANK, mz, tol_da=0.0007),
        P.judge(spectra.extract_eic(SAMPLE, mz, tol_da=0.0007)),
        P.judge(spectra.extract_eic(BLANK, mz, tol_da=0.0007)))
    print(f"  → {cmp['state']}")
    print()
