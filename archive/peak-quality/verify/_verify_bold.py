"""确认界面卡片上到底还有没有残留的 ** 星号。

看截图不够可靠 —— 小字看不清，也可能截的是旧图。
直接把 _render_pollution 渲染出来的 HTML 抓出来，断言里面没有成对的 **。
"""
import os
import sys

os.environ.setdefault("QT_QPA_PLATFORM", "windows")

from PySide6.QtWidgets import QApplication

import app

qapp = QApplication(sys.argv)

w = app.MainWindow()
w.show()
qapp.processEvents()

# 造一个 full_rt 的判定结果（贯穿全程 + 无库命中），这是最有星号风险的一档
fake = {
    "verdict": "pollute",
    "confidence": "high",
    "score": 34,
    "shape": {"imax": 1.5e7, "detect_rate": 0.96, "edge_level": 1.5e7},
    "full_rt": True,
    "reasons": [
        "这个信号贯穿了整条梯度：96% 的扫描都测到它，连梯度最首尾都还有 1.5e+07 的响应。",
        "首尾都有响应，说明这个信号**不依赖保留行为** —— 更可能是流动相、管路或进样溶剂带来的背景，而不是样品成分。",
        "⚠ 注意：背景和真实化合物可能叠在**同一个 m/z** 上。"
        "如果你已确认这个 m/z 是某个代谢物，这条警示说的是它**下面还压着一条背景基线**，"
        "不是否定那个鉴定结果 —— 但定量时会受影响。",
        "建议查一张空白进样：如果空白里同一个位置也有这个信号，就可以确认是背景。",
    ],
    "lib_hit": None,
}

w._render_pollution({"_pollution": fake})
qapp.processEvents()

body = w.pollute_body.text()
title = w.pollute_title.text() if hasattr(w, "pollute_title") else ""

print("=== 标题 ===")
print(title)
print("=== 正文 ===")
print(body)
print()
print("正文里 ** 的个数:", body.count("**"))
if body.count("**") % 2 == 0 and body.count("**") > 0:
    print("!! 还有成对星号没转成 <b>")
else:
    print("OK 没有残留星号")
print("正文里 <b> 的个数:", body.count("<b>"))

w.close()
