# -*- coding: utf-8 -*-
"""分层抽样：MS2 的价值到底集中在哪个质量段。

上一版随机抽 40 个，37 个落在 <400，是抽样偏差。
这一版按质量段分层，各段尽量取等量，才能给出可靠结论。
"""
import sys, io, os, random
sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding='utf-8')
from pyteomics import mzxml
import numpy as np, core

HERE = os.path.dirname(os.path.abspath(__file__))
# ⚠️ 不写死绝对路径（别人 clone 下来会报文件不存在）。
#    默认取 testdata/ 下的 QC-1_POS，也可以命令行指一个。
#    testdata/ 不进仓库，得自己放文件。
PATH = sys.argv[1] if len(sys.argv) > 1 else os.path.join(
    HERE, "testdata", "QC-1_POS.mzXML")

BUCKETS = [(100, 200), (200, 300), (300, 400), (400, 500),
           (500, 600), (600, 750), (750, 950)]
PER_BUCKET = 25

# 先扫全文件，把每个 MS2 的母离子按段归堆
pool = {b: [] for b in BUCKETS}
total_ms2 = 0
with mzxml.read(PATH) as rf:
    for s in rf:
        if s.get("msLevel", 1) != 2:
            continue
        p = s.get("precursorMz", [{}])
        pm = float(p[0].get("precursorMz", 0)) if p else 0
        if pm <= 0:
            continue
        total_ms2 += 1
        mzs = s["m/z array"]
        if len(mzs) < 8:
            continue
        for b in BUCKETS:
            if b[0] <= pm < b[1]:
                pool[b].append(pm)
                break

print(f"文件里 MS2 总数：{total_ms2}")
print()
print("母离子在各质量段的真实分布（全文件，不是抽样）：")
for b in BUCKETS:
    n = len(pool[b])
    pct = 100.0 * n / total_ms2 if total_ms2 else 0
    bar = "#" * int(pct / 2)
    print(f"  {b[0]:>3}-{b[1]:<3}  {n:>6}  {pct:>5.1f}%  {bar}")

print()
print("各段分层抽样 -> 候选式数量（5 ppm，Kind & Fiehn 剪枝）：")
print(f"  {'质量段':<12}{'样本':>5}{'平均':>8}{'中位':>6}{'最大':>6}{'=1个占比':>10}")
print("  " + "-" * 48)

random.seed(11)
rows = []
for b in BUCKETS:
    cands = pool[b]
    if not cands:
        continue
    take = min(PER_BUCKET, len(cands))
    sample = random.sample(cands, take)
    counts = []
    for pm in sample:
        n = core.neutral_mass(pm, "[M+H]+")
        if n <= 0:
            continue
        counts.append(len(core.enumerate_formulas(n, ppm=5.0)))
    if not counts:
        continue
    only1 = 100.0 * sum(1 for c in counts if c <= 1) / len(counts)
    rows.append((b, len(counts), np.mean(counts), np.median(counts), max(counts), only1))
    print(f"  {b[0]:>3}-{b[1]:<8}{len(counts):>5}{np.mean(counts):>8.1f}"
          f"{int(np.median(counts)):>6}{max(counts):>6}{only1:>9.0f}%")

print()
print("结论怎么看：")
print("  『=1个占比』高 -> 候选本来就唯一，MS2 没有区分空间，不做也行")
print("  『中位』大       -> 必须靠 MS2 才能决胜，这是 MS2 的主战场")
