"""从真实数据渲染污染卡片，检查两种新情形的版面。

⚠️ 不再手抄文案（2026-12-25）：上一版把 reasons 写成字面量，
pollution.py 改了文案之后截图还是旧的，验了个假的。
这一版直接把 P.judge / P.compare_blank 的返回喂给界面。

跑法：python _shot_real.py
产物：_shot_real_*.png
"""
import tempfile
import os
import sys

from PySide6.QtWidgets import QApplication

import app as A
import pollution as P
import spectra

BLANK = os.path.join(tempfile.gettempdir(),
         "MolPredict_convert", "Blk_01_POS_15541e12060b94f5", "Blk_01_POS.mzML")
SAMPLE = os.path.join(tempfile.gettempdir(),
          "MolPredict_convert", "SR_1_POS_87a201d13fbcd5a6", "SR_1_POS.mzML")


def pump(qapp, times=12):
    for _ in range(times):
        qapp.processEvents()


def build(mz):
    """跑完整诊断，返回界面要的那一层 dict。"""
    e_s = spectra.extract_eic(SAMPLE, mz, tol_da=0.0007)
    e_b = spectra.extract_eic(BLANK, mz, tol_da=0.0007)
    j_s = P.judge(e_s)
    j_b = P.judge(e_b)
    cmp = P.compare_blank(e_s, e_b, j_s, j_b)
    sents, title = P.blank_sentences(cmp, mz)
    P._apply_blank_verdict(j_s, cmp)
    j_s["blank"] = dict(cmp, path=os.path.basename(BLANK), mz=mz)
    j_s["blank_title"] = title
    return {
        "query": {"mz": mz, "polarity": "POS", "adduct": "[M+H]+", "ppm": 3.2},
        "_pollution": j_s,
        "mzml": SAMPLE,
    }


def shot(qapp, win, name):
    pump(qapp)
    win.repaint()
    pump(qapp, 6)
    win.grab().save(name)
    print("saved", name)


def main():
    cases = [
        # via=level：样品被基质抑制，样品侧没贯穿
        (87.0555, "_shot_real_level.png"),
        # under_peak 的第二种来源：两边都贯穿，但样品峰值是空白的 373 倍
        (114.0664, "_shot_real_underpeak_full.png"),
        # 普通 under_peak：样品侧没贯穿（峰太低够不到 5e5）
        (72.0809, "_shot_real_underpeak.png"),
    ]

    qapp = QApplication(sys.argv)
    win = A.MainWindow()
    win.resize(1280, 900)
    win.show()

    for mz, fname in cases:
        r = build(mz)
        win.mz_edit.setText(f"{mz:.4f}")
        pump(qapp)
        win._render_pollution(r)
        shot(qapp, win, fname)


if __name__ == "__main__":
    main()
