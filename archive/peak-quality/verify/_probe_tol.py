"""为什么 diagnose 对这些强峰抽不出 EIC？

怀疑：四方数据是 profile 模式或中心 m/z 有偏移，
tol_da=0.0007（0.7 mDa）在这些位置上够不着。
用一个已知强峰 631.8041（6.4e9）直接验。
"""
import tempfile
import os

import numpy as np

import spectra

BLANK = os.path.join(tempfile.gettempdir(),
         "MolPredict_convert", "Blk_01_POS_15541e12060b94f5", "Blk_01_POS.mzML")
SAMPLE = os.path.join(tempfile.gettempdir(),
          "MolPredict_convert", "SR_1_POS_87a201d13fbcd5a6", "SR_1_POS.mzML")

MZ = 631.8041

print("=" * 78)
print(f"检查 {MZ} 附近的原始谱峰")
print("=" * 78)

# 看几张谱，打印这个 m/z 附近 ±0.05 的所有峰
for i, (scan, rt, mzs, intens) in enumerate(
        spectra.load_spectra(SAMPLE, ms_level=1)):
    near = [(float(m), float(v)) for m, v in zip(mzs, intens)
            if abs(float(m) - MZ) < 0.05]
    if near and max(v for _, v in near) > 1e8:
        print(f"\n扫描 #{scan}  RT={rt/60:.3f} min  "
              f"该窗口 {len(near)} 个峰")
        for m, v in sorted(near, key=lambda x: -x[1])[:6]:
            d = (m - MZ) * 1000
            print(f"    m/z {m:.5f}   Δ={d:+7.2f} mDa   强度 {v:.3e}")
        if i > 40:
            break

print()
print("=" * 78)
print(f"用不同容差跑 extract_eic({{MZ}})")
print("=" * 78)
for tol in (0.0007, 0.002, 0.005, 0.01, 0.02):
    e = spectra.extract_eic(SAMPLE, MZ, tol_da=tol)
    print(f"  tol={tol*1000:5.2f} mDa → n_hit={e.get('n_hit'):5d}  "
          f"n_scans={e.get('n_scans'):5d}  imax={e.get('int_max', 0):.2e}")

print()
print("=" * 78)
print("用 find_mz_spectrum 找这个峰的真实 m/z")
print("=" * 78)
r = spectra.find_mz_spectrum(SAMPLE, MZ, tol_da=0.02)
if r:
    print(f"  {r}")
else:
    print("  没找到")
