"""反过来找：空白里贯穿全程、样品里也有的 m/z。

上一轮从样品出发找强峰，结果大部分是正常色谱峰（覆盖范围窄），
空白里也没有 —— 判 pass / no_info 都对，但验不到 confirm。

confirm 的前提是「两边都贯穿全程」。所以要先从**空白**里找出
贯穿型信号（背景污染的定义就是这个），再看同样位置样品里有没有。
这才是真正能验 confirm 是否判对的方向。
"""
import tempfile
import os
import sys
from collections import defaultdict

import pollution as P
import spectra

BLANK = os.path.join(tempfile.gettempdir(),
         "MolPredict_convert", "Blk_01_POS_15541e12060b94f5", "Blk_01_POS.mzML")
SAMPLE = os.path.join(tempfile.gettempdir(),
          "MolPredict_convert", "SR_1_POS_87a201d13fbcd5a6", "SR_1_POS.mzML")


def persistent_mz(path, min_scans_frac=0.85, min_int=1e5, limit=40):
    """找在**大部分扫描**里都出现的 m/z —— 也就是贯穿型/背景型信号。

    判据：出现在 >= 85% 的谱里，且强度不低于 min_int。
    这和「最强峰」是两回事：正常化合物只在窄时间窗里出现。
    """
    counts = defaultdict(int)
    peak = defaultdict(float)
    n = 0
    for scan, rt, mzs, intens in spectra.load_spectra(path, ms_level=1):
        n += 1
        seen = set()
        for mz, inten in zip(mzs, intens):
            mz = round(float(mz), 4)
            if inten >= min_int:
                seen.add(mz)
                if inten > peak[mz]:
                    peak[mz] = float(inten)
        for mz in seen:
            counts[mz] += 1

    print(f"  扫了 {n} 张谱，{len(counts)} 个 m/z 曾达到 {min_int:.0e}")
    thr = int(n * min_scans_frac)
    pers = [(mz, c, peak[mz]) for mz, c in counts.items() if c >= thr]
    pers.sort(key=lambda x: -x[2])
    print(f"  其中 {len(pers)} 个出现在 >= {min_scans_frac*100:.0f}% 的谱里")
    return pers[:limit], n


print("=" * 88)
print("空白 Blk_01_POS：贯穿型 m/z（背景污染的候选）")
print("=" * 88)
pers, nb = persistent_mz(BLANK)

if not pers:
    print("\n  空白里没有贯穿型信号 —— 这份空白很干净，")
    print("  那 confirm 这一类在它身上验不到（只能验 overturn/irrelevant）。")
    sys.exit(0)

print(f"\n{'m/z':>11}{'出现谱数':>9}{'占比':>8}{'空白峰值':>11}")
print("-" * 42)
for mz, c, pk in pers:
    print(f"{mz:11.4f}{c:9d}{c/nb*100:7.0f}%{pk:11.2e}")
