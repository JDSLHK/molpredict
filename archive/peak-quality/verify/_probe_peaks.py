"""同批 blank + 样品：找出两边都有信号的 m/z，逐项跑 diagnose 看结论。

思路：
  ① 先在样品里扫一遍，找出信号强的 m/z（这些是用户真会去查的位置）
  ② 对每个位置跑完整 diagnose（带 blank），看判成什么
  ③ 同时看不带 blank 的结论，对比「加空白前后有什么变化」

这一步只出原始结果，不做人工判读 —— 判得对不对要人看。
"""
import tempfile
import os
import sys

import numpy as np

import pollution as P
import spectra

BLANK = os.path.join(tempfile.gettempdir(),
         "MolPredict_convert", "Blk_01_POS_15541e12060b94f5", "Blk_01_POS.mzML")
SAMPLE = os.path.join(tempfile.gettempdir(),
          "MolPredict_convert", "SR_1_POS_87a201d13fbcd5a6", "SR_1_POS.mzML")


def top_mz(path, n=25, min_int=5e6):
    """扫全文件，返回信号最强的 n 个 m/z（按最大强度）。

    load_spectra 返回 (scan_num, rt_seconds, mz_array, intensity_array)。
    """
    from collections import defaultdict
    peaks = defaultdict(float)
    total = 0
    for scan, rt, mzs, intens in spectra.load_spectra(path, ms_level=1):
        for mz, inten in zip(mzs, intens):
            mz = round(float(mz), 4)     # 归一到 4 位小数再比
            if inten > peaks[mz]:
                peaks[mz] = float(inten)
        total += 1
    print(f"  扫了 {total} 张谱，{len(peaks)} 个不同 m/z")

    items = sorted(peaks.items(), key=lambda x: -x[1])
    return [(mz, it) for mz, it in items if it >= min_int][:n]


print("=" * 78)
print("样品 SR_1_POS 里信号最强的 m/z")
print("=" * 78)
tops = top_mz(SAMPLE, n=20)
for mz, it in tops:
    print(f"  {mz:12.4f}   {it:.2e}")
