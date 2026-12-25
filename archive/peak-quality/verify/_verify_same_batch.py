"""同批采集的空白 + 样品：验证可比性闸门放不放行。

这是整个空白比对功能的前提。两头都得验：
  放行 —— 闸门把同批数据也拦了，功能对用户就完全没用
  拦住 —— 闸门对任意两份数据都放行，它就没起到保护作用

数据：testdata/same/{Blk_01_POS, SR_1_POS}.raw（同批、同方法、POS）
参照：上一轮那两份「随手找的历史数据」，应当被拦下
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

# 挑几个实际有信号的位置来抽 EIC。先不指定 m/z ——
# extract_eic 需要一个 m/z，但闸门只看 rt_span/n_scans，
# 这两项跟 m/z 无关（同一份文件的梯度长度和扫描数是固定的）。
TEST_MZ = [114.0662, 102.1280, 149.0233, 118.0863]


def one(mz, label):
    """抽一份 EIC 并打印色谱条件。"""
    e = spectra.extract_eic(SAMPLE, mz, tol_da=0.0007)
    e = None
    return e


def eic_of(path, mz=114.0662):
    return spectra.extract_eic(path, mz, tol_da=0.0007)


def main():
    for p, n in ((SAMPLE, "样品 SR_1_POS"), (BLANK, "空白 Blk_01_POS")):
        if not os.path.exists(p):
            print(f"缺文件：{p}")
            return 1

    print("=" * 70)
    print("① 两份数据的色谱条件")
    print("=" * 70)

    es = eic_of(SAMPLE, 114.0662)
    eb = eic_of(BLANK, 114.0662)

    for lab, e in (("样品 SR_1_POS", es), ("空白 Blk_01_POS", eb)):
        n = int(e.get("n_scans") or 0)
        span = float(e.get("rt_span") or 0)
        rate = n / span if span > 0 else 0
        print(f"\n{lab}")
        print(f"  RT 范围   : {e.get('rt_min'):.3f} – {e.get('rt_max'):.3f} min")
        print(f"  梯度长度  : {span:.3f} min")
        print(f"  扫描数    : {n}")
        print(f"  扫描速率  : {rate:.1f} 张/min")
        print(f"  命中点    : {e.get('n_hit')}")

    print()
    print("=" * 70)
    print("② 可比性闸门判定")
    print("=" * 70)
    cmp_ok = P.check_comparable(es, eb)
    print(f"  ok      : {cmp_ok['ok']}")
    print(f"  梯度差  : {cmp_ok['span_diff']*100:.1f}%（容差 10%）")
    print(f"  原因    : {cmp_ok['reasons'] or '无 —— 通过'}")

    print()
    print("  判定：" + ("✓ 放行，可以做空白比对"
                      if cmp_ok["ok"] else "✗ 拦下（同批数据被误伤！）"))

    return 0 if cmp_ok["ok"] else 1


if __name__ == "__main__":
    sys.exit(main())
