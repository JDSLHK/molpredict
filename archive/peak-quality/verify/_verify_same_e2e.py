"""同批 blank + 样品：逐 m/z 跑 diagnose，看空白比对结论对不对。

这一步是整个 v1.1.3 空白功能的**第一次真值检验**。
前面的测试全是造数据验逻辑（confirm 会不会把 verdict 提上去之类），
从没验过「判成 confirm 的那个 m/z，在空白里是不是真的有」。

做法：
  ① 在样品里找出信号强、且彼此不重叠的 m/z（同位素簇合并）
  ② 每个位置跑两遍 diagnose：不带 blank / 带 blank
  ③ 打印判定变化 + 空白侧实测数值，人看结论合不合理

判得对不对的标准（泰哥的领域知识）：
  - 样品强、空白也强 → 应该是 confirm（背景）
  - 样品强、空白几乎没有 → 应该是 overturn 或 irrelevant，不该 confirm
  - 两边都弱 → 不该下结论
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


def strong_clusters(path, min_int=3e8, gap=0.02, limit=20):
    """找信号强的 m/z，并把同位素簇合并成一个代表值。

    631.8041 / 631.8046 / 631.8042 其实是同一个峰的不同同位素峰，
    逐个跑诊断没意义，还会让报告长得像在灌水。合并规则：
    同一个强度量级的相邻 m/z（间隔 < gap）只保留最强那个。
    """
    from collections import defaultdict
    peaks = defaultdict(float)
    for scan, rt, mzs, intens in spectra.load_spectra(path, ms_level=1):
        for mz, inten in zip(mzs, intens):
            mz = round(float(mz), 4)
            if inten > peaks[mz]:
                peaks[mz] = float(inten)

    items = sorted(((mz, it) for mz, it in peaks.items() if it >= min_int),
                   key=lambda x: x[0])

    out = []
    i = 0
    while i < len(items):
        mz0, it0 = items[i]
        j = i + 1
        best = (mz0, it0)
        while j < len(items) and items[j][0] - items[j - 1][0] <= gap:
            if items[j][1] > best[1]:
                best = items[j]
            j += 1
        out.append(best)
        i = j

    out.sort(key=lambda x: -x[1])
    return out[:limit]


def fmt(v):
    return f"{v:.2e}"


def main():
    for p in (BLANK, SAMPLE):
        if not os.path.exists(p):
            print(f"缺文件：{p}")
            return 1

    print("=" * 90)
    print("找出样品里信号最强的独立 m/z（同位素簇已合并）")
    print("=" * 90)
    cands = strong_clusters(SAMPLE, min_int=3e8, limit=16)
    for mz, it in cands:
        print(f"  {mz:12.4f}  {fmt(it)}")

    print()
    print("=" * 90)
    print("逐 m/z 诊断：不带空白 vs 带空白")
    print("=" * 90)

    rows = []
    for mz, _it in cands:
        base = P.diagnose(SAMPLE, mz, mode="POS")
        both = P.diagnose(SAMPLE, mz, mode="POS", blank_path=BLANK)

        b = both.get("blank") or {}
        rows.append({
            "mz": mz,
            "v0": base.get("verdict"),
            "s0": base.get("score"),
            "full0": bool(base.get("full_rt")),
            "v1": both.get("verdict"),
            "s1": both.get("score"),
            "state": b.get("state"),
            "sl": b.get("sample_level", 0),
            "bl": b.get("blank_level", 0),
            "bi": b.get("blank_imax", 0),
            "bd": b.get("blank_detect", 0),
            "ev": both.get("evidence"),
        })
        print(".", end="", flush=True)
    print()

    print()
    hdr = (f"{'m/z':>11}  {'原判定':<8}{'新判定':<8}{'空白状态':<14}"
           f"{'样品响应':>9}{'空白响应':>9}{'空白最大':>9}{'覆盖':>6}")
    print(hdr)
    print("-" * len(hdr.encode("gbk", errors="replace")))

    for r in rows:
        print(f"{r['mz']:11.4f}  {r['v0']:<8}{r['v1']:<8}"
              f"{str(r['state']):<14}"
              f"{fmt(r['sl']):>9}{fmt(r['bl']):>9}{fmt(r['bi']):>9}"
              f"{r['bd']*100:>5.0f}%")

    # 统计
    print()
    from collections import Counter
    c = Counter(r["state"] for r in rows)
    print("状态分布：", dict(c))

    return 0


if __name__ == "__main__":
    sys.exit(main())
