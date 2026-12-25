"""对空白里的贯穿型 m/z 跑完整诊断 —— 这才是 confirm 的真检验。

空白里贯穿、样品里也有 → 应当 confirm（确认为系统背景）
空白里贯穿、样品里没有 → 应当 irrelevant（背景没污染到这档）

这两个都是「空白有话说」的情况，前面从样品出发找不到，
所以上一轮的检验方向反了。
"""
import tempfile
import os
import sys

import pollution as P
import spectra

BLANK = os.path.join(tempfile.gettempdir(),
         "MolPredict_convert", "Blk_01_POS_15541e12060b94f5", "Blk_01_POS.mzML")
SAMPLE = os.path.join(tempfile.gettempdir(),
          "MolPredict_convert", "SR_1_POS_87a201d13fbcd5a6", "SR_1_POS.mzML")

TARGETS = [100.0759, 111.0919, 72.0809]


def show(mz):
    print("=" * 88)
    print(f"m/z {mz}")
    print("=" * 88)

    e_s = spectra.extract_eic(SAMPLE, mz, tol_da=0.0007)
    e_b = spectra.extract_eic(BLANK, mz, tol_da=0.0007)

    for lab, e in (("样品", e_s), ("空白", e_b)):
        sh = P.eic_shape(e)
        if not sh:
            print(f"  {lab}: 没有信号")
            continue
        print(f"  {lab}: 命中 {e['n_hit']}/{e['n_scans']} "
              f"({e['n_hit']/e['n_scans']*100:.0f}%)  "
              f"imax={sh['imax']:.2e}  "
              f"中位比={sh['med_ratio']:.3f}  "
              f"首尾={sh['edge_frac']:.3f}  "
              f"覆盖={sh['rt_frac']:.0%}  "
              f"峰位={sh['peak_pos']:.2f}")

    j_s = P.judge(e_s)
    j_b = P.judge(e_b)
    print(f"  样品 judge: {j_s['verdict']} {j_s['score']:.0f}分 "
          f"full_rt={j_s['full_rt']}")
    print(f"  空白 judge: {j_b['verdict']} {j_b['score']:.0f}分 "
          f"full_rt={j_b['full_rt']}")

    cmp = P.compare_blank(e_s, e_b, j_s, j_b)
    print(f"  >>> 空白状态: {cmp['state']}")

    both = P.diagnose(SAMPLE, mz, mode="POS", blank_path=BLANK)
    print(f"  >>> 最终判定: {both['verdict']}  可信度={both['confidence']}"
          f"  证据={both['evidence']}")
    bt = both.get("blank_title")
    if bt:
        print(f"  >>> 标题: {bt}")
    print()

    return cmp["state"], both


res = {}
for mz in TARGETS:
    st, both = show(mz)
    res[mz] = (st, both["verdict"], both["evidence"])

print("=" * 88)
print("汇总")
print("=" * 88)
for mz, (st, v, ev) in res.items():
    print(f"  {mz:10.4f}  空白状态={st:<12} 判定={v:<8} 证据={ev}")
