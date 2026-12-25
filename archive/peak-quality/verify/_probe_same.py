"""同批采集的空白+样品，验证可比性闸门放不放行。

这是整个空白比对功能的前提：如果闸门把同批数据也拦了，
那这个功能对用户就完全没用；如果它对不同批的数据也放行，
那它就没起到保护作用。两头都得验。

数据：testdata/same/{Blk_01_POS, SR_1_POS}.raw
"""
import tempfile
import os
import sys

import numpy as np

import pollution as P

BLANK = os.path.join(tempfile.gettempdir(),
         "MolPredict_convert", "Blk_01_POS_15541e12060b94f5", "Blk_01_POS.mzML")
SAMPLE = os.path.join(tempfile.gettempdir(),
          "MolPredict_convert", "SR_1_POS_87a201d13fbcd5a6", "SR_1_POS.mzML")

for p in (BLANK, SAMPLE):
    if not os.path.exists(p):
        print(f"缺文件：{p}")
        sys.exit(1)


def eic_stats(path, label):
    """抽 EIC 只看色谱条件（不需要具体 m/z）。"""
    import spectra
    # 直接读 TIC 概览，用来算梯度长度和扫描速率
    info = spectra.file_overview(path)
    print(f"\n=== {label} ===")
    for k, v in info.items():
        print(f"  {k}: {v}")
    return info


# 先看能不能拿到文件概览
import inspect
print("spectra 里和概览相关的函数：")
for n, f in inspect.getmembers(__import__("spectra"), inspect.isfunction):
    if any(k in n.lower() for k in ("overview", "summary", "tic", "info",
                                    "meta", "scan", "range")):
        print(f"  {n}{inspect.signature(f)}")
