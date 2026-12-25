# -*- coding: utf-8 -*-
"""全文件压力测试：MS2 接入后，整体表现如何。

关注三件事：
1. MS2 命中率（多少 MS1 峰能配上 MS2）
2. MS2 换掉 Top1 的频率（换得太频繁说明判据不稳）
3. 可信度分布是否合理
"""
import sys, io, os, random, time
sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding='utf-8')
from pyteomics import mzxml
import core, solve

HERE = os.path.dirname(os.path.abspath(__file__))
# ⚠️ 不写死绝对路径（别人 clone 下来会报文件不存在）。
#    默认取 testdata/ 下的 QC-1_POS，也可以命令行指一个。
#    testdata/ 不进仓库，得自己放文件。
PATH = sys.argv[1] if len(sys.argv) > 1 else os.path.join(
    HERE, "testdata", "QC-1_POS.mzXML")

# 收集所有 MS1 的强峰（占基峰 > 5%），按质量段分层抽 40 个
strong = []
with mzxml.read(PATH) as rf:
    for s in rf:
        if s.get("msLevel", 1) != 1:
            continue
        mzs = s["m/z array"]; ints = s["intensity array"]
        if len(mzs) == 0:
            continue
        base = float(max(ints))
        for m, i in zip(mzs.tolist(), ints.tolist()):
            if 100 < m < 950 and i > 0.05 * base:
                strong.append((m, i / base * 100))
        if len(strong) > 3000:
            break

print(f"收集到 {len(strong)} 个强峰（>5% 基峰）")

# 分层抽样
random.seed(13)
buckets = {}
for m, rel in strong:
    k = int(m // 100) * 100
    buckets.setdefault(k, []).append((m, rel))

sample = []
for k in sorted(buckets):
    v = buckets[k]
    sample.extend(random.sample(v, min(8, len(v))))
print(f"分层抽样 {len(sample)} 个（每 100 Da 段最多 8 个）")
print()

t0 = time.time()
stats = {"ms2_found": 0, "ms2_used": 0, "top_changed": 0,
         "rel": {"high": 0, "medium": 0, "low": 0}}
by_bucket = {}
details = []

for mz, rel in sample:
    try:
        r = solve.solve_from_file(mz, PATH, "POS")
    except Exception as e:
        print(f"  m/z {mz:.4f} 异常：{e}")
        continue
    if "error" in r and not r.get("candidates"):
        continue

    stats["rel"][r["reliability"]] = stats["rel"].get(r["reliability"], 0) + 1
    ms2 = r.get("ms2")
    if ms2:
        stats["ms2_found"] += 1
        if ms2.get("n_frags", 0) >= 4:
            stats["ms2_used"] += 1
    if r.get("ms2_changed_top"):
        stats["top_changed"] += 1

    k = int(mz // 100) * 100
    b = by_bucket.setdefault(k, {"n": 0, "ms2": 0, "chg": 0, "high": 0})
    b["n"] += 1
    if ms2 and ms2.get("n_frags", 0) >= 4:
        b["ms2"] += 1
    if r.get("ms2_changed_top"):
        b["chg"] += 1
    if r["reliability"] == "high":
        b["high"] += 1

    details.append((mz, rel, r["top_formula"], r["reliability"],
                    r["n_candidates_total"],
                    (ms2 or {}).get("n_frags", 0),
                    bool(r.get("ms2_changed_top"))))

dt = time.time() - t0
n = sum(b["n"] for b in by_bucket.values())

print(f"耗时 {dt:.1f} 秒，{n} 个样本，平均 {dt/max(n,1):.2f} 秒/个")
print()
print(f"MS2 找到：{stats['ms2_found']}/{n} = {stats['ms2_found']/max(n,1)*100:.0f}%")
print(f"MS2 可用：{stats['ms2_used']}/{n} = {stats['ms2_used']/max(n,1)*100:.0f}%")
print(f"MS2 换掉 Top1：{stats['top_changed']}/{stats['ms2_used']} = "
      f"{stats['top_changed']/max(stats['ms2_used'],1)*100:.0f}%")
print(f"可信度分布：{stats['rel']}")
print()
print(f"{'质量段':<10}{'样本':>5}{'有MS2':>7}{'换Top1':>7}{'HIGH':>6}")
print("-" * 38)
for k in sorted(by_bucket):
    b = by_bucket[k]
    print(f"{k}-{k+100:<6}{b['n']:>5}{b['ms2']:>7}{b['chg']:>7}{b['high']:>6}")

print()
print("明细（前 25 个）：")
print(f"{'m/z':>10}{'峰占比':>7} {'Top1':<18}{'可信':<7}{'候选':>5}{'碎片':>5}{'换':>3}")
print("-" * 62)
for mz, rel, f, r, nc, nf, ch in details[:25]:
    print(f"{mz:>10.4f}{rel:>6.1f}% {(f or '--'):<18}{r:<7}{nc:>5}{nf:>5}"
          f"{'换' if ch else '':>3}")
