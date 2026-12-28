"""重拍 01 / 02 两张截图 —— 必须是「选了文件」的状态（2026-12-28）

问题
----
原来这两张（docs/screenshots/result_high.png 与 isotope.png）顶栏写着
「未选文件（只按质量推断）」，左边评分板却是 83 分四星、同位素 99 分、
二级谱 75 分 —— 这些分数只有**带文件**才可能出。
不带文件时实测是 25 分一星、同位素 0 分。

同一张图里两个互相否定的状态，贴到知乎上会被一眼看穿。
所以重拍：走 _set_file() 真选文件，再把 solve_from_file 的结果喂给
_on_result()，界面每个数字都是程序自己画的。

跑法：python _shoot_high.py
"""
import os
import sys

# 不能用 offscreen —— 中文字会变方块（见 _shoot_mid.py 的说明）
os.environ.pop("QT_QPA_PLATFORM", None)

from PySide6.QtWidgets import QApplication

import solve

HERE = os.path.dirname(os.path.abspath(__file__))
QC = os.path.join(HERE, "testdata", "QC-1_POS.mzXML")
OUT = os.path.join(HERE, "docs", "screenshots")
FIT = os.path.join(HERE, "文章", "配图")

MZ = 182.0812
PPM = 5.0

# tab 下标：候选式0 RDBE1 同位素2 二级谱3 加合物4 完整报告5
SHOTS = (
    (0, "result_high.png", "01_候选分子式.png"),
    (2, "isotope.png", "02_同位素对比.png"),
)


def main():
    if not os.path.isfile(QC):
        raise SystemExit("缺 %s" % QC)
    os.makedirs(OUT, exist_ok=True)

    app = QApplication.instance() or QApplication(sys.argv)

    print("分析 m/z %.4f …" % MZ)
    res = solve.solve_from_file(MZ, QC, polarity="POS", adduct="[M+H]+", ppm=PPM)
    if "spectrum" not in res:
        raise SystemExit("%.4f 没找到谱" % MZ)

    g = solve.grade_result(res)
    print("候选 %d，%s 分 ★%s（mz=%s iso=%s ms2=%s）"
          % (len(res.get("candidates") or []), g["fit_score"], g["stars"],
             g["mz_score"], g["iso_score"], g["ms2_score"]))

    import app as gui

    w = gui.MainWindow()
    w.resize(1180, 760)
    w.mz_edit.setText("%.4f" % MZ)
    w.rb_pos.setChecked(True)
    w._set_file(QC)
    w._on_result(res)
    app.processEvents()

    for tab_idx, shot_name, fit_name in SHOTS:
        w.tabs.setCurrentIndex(tab_idx)
        app.processEvents()
        p1 = os.path.join(OUT, shot_name)
        w.grab().save(p1)
        print("写出 %s  (%d 字节)" % (shot_name, os.path.getsize(p1)))
        if os.path.isdir(FIT):
            p2 = os.path.join(FIT, fit_name)
            w.grab().save(p2)
            print("  -> 同步 %s" % fit_name)


if __name__ == "__main__":
    main()
