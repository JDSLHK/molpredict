"""抓 _shot_blank.py 里第③张卡片（没空白）渲染出来的真实 HTML。

前面用自造数据验证时星号是转好的，但截图里始终有星号 ——
说明截图那条路径和自造数据走的不是同一支。直接把 HTML 打出来看。
"""
import sys

from PySide6.QtWidgets import QApplication

import app as A
import importlib.util

spec = importlib.util.spec_from_file_location("shot", "_shot_blank.py")
shot_mod = importlib.util.module_from_spec(spec)
sys.modules["shot"] = shot_mod
spec.loader.exec_module(shot_mod)

qapp = QApplication(sys.argv)
win = A.MainWindow()
win.resize(1280, 860)
win.show()
win.mz_edit.setText("114.0662")
for _ in range(12):
    qapp.processEvents()

r3 = shot_mod.fake_res(
    114.0662, "suspect",
    [
        "这个信号贯穿了整条梯度：98% 的扫描都能测到它，"
        "连梯度的首尾都还有 1.8e+06 的响应，但干扰库里没有能对上的条目。",
        "化合物要在色谱柱上保留才会被洗脱，它的信号只能出现在一段有限的时间窗里。"
        "首尾都有响应，说明这个信号**不依赖保留行为** —— "
        "更可能是流动相、管路或进样溶剂带来的背景，而不是样品成分。",
        "⚠ 注意：背景和真实化合物可能叠在**同一个 m/z** 上。",
        "建议查一张空白进样：如果空白里同一个位置也有这个信号，就可以确认是背景。",
    ],
    full_rt=True)

win._render_pollution(r3)
for _ in range(6):
    qapp.processEvents()

body = win.pollute_body.text()
print("=== 正文 ===")
print(body)
print()
print("** 个数:", body.count("**"))
print("<b> 个数:", body.count("<b>"))
print("title:", win.pollute_title.text() if hasattr(win, "pollute_title") else "-")
