"""重拍 result_mid.png / rdbe.png —— 用真实的 768.5390（2026-12-28）

背景
----
原来这两张截图是 760.5851 的界面。但 760.5851 在 QC-1_POS 里根本不存在
（最近的真峰是 760.5797，差 7.2 ppm），旧代码靠 tol_da=0.02 把它兜住了。
容差收紧后这条路径已经报「找不到这个峰」，截图必须换成真实峰。

768.5390 是真实峰（scan 456, RT 0.51），三项证据齐全且恰好演示「短板优先」：
质量 99、同位素 95、二级谱 0 → 32 分二星。

实现要点
--------
`_on_analyze()` 是异步的（起 AnalyzeWorker 线程，done 信号回 `_on_result`），
在 offscreen 里靠事件循环等它跑完很别扭。这里直接调 `solve.solve_from_file()`
拿结果，再喂给 `_on_result(res)` —— 跟 worker 走的是同一个函数、同一个 dict，
界面状态完全一致，只是省掉了线程。

跑法：python _shoot_mid.py
"""
import os
import sys

# ⚠️ 不能用 offscreen（2026-12-28）
# ----------------------------------
# 试过 `QT_QPA_PLATFORM=offscreen`，抓出来的图里中文字全是方块 ——
# offscreen 平台插件不走 Windows 的字体后端，找不到中文字形。
# 跟 _shoot_convert.py 一样在真实平台上跑：窗口不显示，但字体是真渲染的。
os.environ.pop("QT_QPA_PLATFORM", None)

from PySide6.QtWidgets import QApplication

import solve

HERE = os.path.dirname(os.path.abspath(__file__))
QC = os.path.join(HERE, "testdata", "QC-1_POS.mzXML")
OUT = os.path.join(HERE, "docs", "screenshots")

MZ = 768.5390
PPM = 5.0

# tab 下标 -> 文件名（addTab 顺序：候选式0 RDBE1 同位素2 二级谱3 加合物4 完整报告5）
SHOTS = ((0, "result_mid.png"), (1, "rdbe.png"))


def main():
    if not os.path.isfile(QC):
        raise SystemExit("缺 %s" % QC)
    os.makedirs(OUT, exist_ok=True)

    app = QApplication.instance() or QApplication(sys.argv)

    print("分析 m/z %.4f …" % MZ)
    res = solve.solve_from_file(MZ, QC, polarity="POS", adduct="[M+H]+", ppm=PPM)
    if "spectrum" not in res:
        raise SystemExit("%.4f 没找到谱，先确认数据没变" % MZ)
    cands = res.get("candidates") or []
    print("候选 %d 个，Top1 %s，fit=%s"
          % (len(cands),
             cands[0]["formula"] if cands else "—",
             res.get("fit", "—")))

    import app as gui

    w = gui.MainWindow()
    w.resize(1180, 760)
    w.mz_edit.setText("%.4f" % MZ)
    w.rb_pos.setChecked(True)
    w._set_file(QC)          # 走真实入口，file_label / clear_btn 都会同步
    w._on_result(res)        # 等价于 worker.done 信号
    app.processEvents()

    for tab_idx, name in SHOTS:
        w.tabs.setCurrentIndex(tab_idx)
        app.processEvents()
        path = os.path.join(OUT, name)
        ok = w.grab().save(path)
        print("写出 %s  (%s, %d 字节)"
              % (name, "ok" if ok else "失败",
                 os.path.getsize(path) if os.path.exists(path) else 0))


if __name__ == "__main__":
    main()
