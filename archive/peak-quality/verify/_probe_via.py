"""检查 confirm_via 的分布，确认 shape / level 两条路各覆盖什么。"""
import os, tempfile
import pollution as P
import spectra

BLANK = os.path.join(tempfile.gettempdir(),
         "MolPredict_convert", "Blk_01_POS_15541e12060b94f5", "Blk_01_POS.mzML")
SAMPLE = os.path.join(tempfile.gettempdir(),
          "MolPredict_convert", "SR_1_POS_87a201d13fbcd5a6", "SR_1_POS.mzML")

CASES = {
    "可疑6个": [113.1076, 157.1339, 87.0555, 115.1232, 89.0711, 97.0762],
    "under_peak对照": [72.0809, 118.0865, 86.0966],
    "原confirm对照": [100.0759, 111.0919],
}

print(f"{'m/z':>10}{'状态':<12}{'via':<8}{'s_full':<8}{'b_full':<8}"
      f"{'样/空':>7}  标题")
print("=" * 92)

for label, cases in CASES.items():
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
        _, title = P.blank_sentences(cmp, mz)
        print(f"{mz:10.4f}{cmp['state']:<12}"
              f"{cmp.get('confirm_via') or '-':<8}"
              f"{str(cmp['sample_full_rt']):<8}{str(cmp['blank_full_rt']):<8}"
              f"{(si/bi if bi else 0):>7.2f}  {title or '(无标题)'}")

        # 打印文案，检查措辞是否符合实际情况
        sents, _ = P.blank_sentences(cmp, mz)
        for s in sents:
            print(f"{'':>12}{s}")
