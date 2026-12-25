"""端到端验证「选 .raw → 确认框 → 进度条 → 索引就绪」这条链路。

为什么不写成一个完整的自动化点击脚本
====================================
`QDialog.exec()` 是**阻塞的模态循环**：`_on_pick_file()` 一进去就不返回，
外层拿不到控制权去点按钮。想自动化只能靠定时器在 exec 内部的事件循环里
操作控件，链条一长就极难维护，而且失败时报不出到底哪一步卡住。

所以拆成两个互不依赖的验证：

  ① **真实交互验证** —— 直接驱动两个对话框（真转换、真进度、真取消），
     检查进度是否单调前进、取消是否真的杀掉进程、失败态是否正常显示。
     这部分截图留下，肉眼也能看。

  ② **流程串联验证** —— 把两个对话框替换成「自动点确定」的替身，
     跑 `_on_pick_file()`，检查它最终交给索引线程的是 **mzML 路径**
     而不是 .raw，并且没有二次转换。

跑法：
    python test_convert_ui.py
"""
import os
import sys
import time

os.environ.pop("QT_QPA_PLATFORM", None)

from PySide6.QtCore import Qt
from PySide6.QtWidgets import QApplication, QDialog

import app as A

HERE = os.path.dirname(os.path.abspath(__file__))
RAW = os.path.join(HERE, "testdata", "Blk_01_POS.raw")
SHOTS = os.path.join(HERE, "_shots")
os.makedirs(SHOTS, exist_ok=True)

results = []


def ok(name, cond, detail=""):
    results.append((name, bool(cond), detail))
    print(f"  [{'OK' if cond else 'FAIL'}] {name}" + (f"　{detail}" if detail else ""))
    return cond


def pump(ms=200):
    t0 = time.monotonic()
    while time.monotonic() - t0 < ms / 1000:
        QApplication.processEvents()


# ══ ① 真实交互：进度、取消、失败 ══════════════════════════════════

def test_progress_real(app):
    """真跑一次转换，看进度是不是真的在动。"""
    print("\n[1] 真实转换：进度条")
    import spectra
    # ⚠️ 必须先删缓存（2026-12-24）
    # 第一次跑这个测试时忘了删，结果缓存命中、0 秒返回，
    # 进度条从来没动过就跳到 1000 —— 测的其实是缓存路径，不是进度。
    old = spectra.cached_readable(RAW)
    if old and os.path.exists(old):
        os.remove(old)

    d = A.ConvertProgressDialog(RAW)
    d.setStyleSheet(A.MainWindow._dialog_style())
    d.show()

    worker = A.ConvertWorker(RAW, msconvert=spectra.find_msconvert(),
                             out_dir=spectra.default_convert_dir(RAW))
    worker.tick.connect(d.on_tick)
    worker.ok.connect(d.on_ok)
    worker.fail.connect(d.on_fail)

    vals = []
    shot_done = [False]
    worker.start()
    t0 = time.monotonic()
    while worker.isRunning() and time.monotonic() - t0 < 120:
        QApplication.processEvents()
        v = d.bar.value()
        if v > 0 and (not vals or vals[-1] != v):
            vals.append(v)
        # 进度到 40%~70% 之间抓一张，用来说明真实进度长什么样
        if not shot_done[0] and 400 < v < 700:
            d.grab().save(os.path.join(SHOTS, "e2e_progress.png"))
            shot_done[0] = True
        pump(60)

    pump(600)     # 让最后几个 queued 信号落地
    ok("进度条确实在走", len(vals) >= 3, f"采到 {len(vals)} 个不同的进值")
    ok("进度单调不减", all(b >= a for a, b in zip(vals, vals[1:])), f"{vals}")
    ok("结束时到 100%", d.bar.value() == 1000, f"实际 {d.bar.value()}/1000")
    ok("done_ok 为真", d.done_ok)
    d.close()


def test_cancel_real(app):
    """转换中途取消，进程必须真的被杀掉，且不留半截文件。"""
    print("\n[2] 真实转换：取消")
    import shutil

    import spectra
    out = os.path.join(spectra.convert_root(), "cancel_test")
    shutil.rmtree(out, ignore_errors=True)

    d = A.ConvertProgressDialog(RAW)
    d.setStyleSheet(A.MainWindow._dialog_style())
    d.show()
    worker = A.ConvertWorker(RAW, msconvert=spectra.find_msconvert(), out_dir=out)
    worker.tick.connect(d.on_tick)
    worker.ok.connect(d.on_ok)
    worker.fail.connect(d.on_fail)
    # ⚠️ 必须把 worker 挂到对话框上（2026-12-24）
    # 正常路径是 pd.start(worker) 里做的，这里手动连线就得自己挂。
    # 不挂的话 _on_cancel 看到 self.worker is None，会直接 reject 关窗 ——
    # 进程还在后台跑到结束，写出一个完整文件，取消等于没生效。
    d.worker = worker
    worker.start()

    # 等到进度动起来（说明 msconvert 真的在写文件了）
    t0 = time.monotonic()
    while d.bar.value() == 0 and time.monotonic() - t0 < 30:
        QApplication.processEvents()
        pump(50)

    d._on_cancel()
    t0 = time.monotonic()
    while worker.isRunning() and time.monotonic() - t0 < 15:
        QApplication.processEvents()
        pump(50)
    pump(500)     # 等 fail 信号（queued）投递到主线程

    ok("取消后线程已停止", not worker.isRunning())
    ok("取消有明确回报", "已取消" in (d.failed_msg or ""), d.failed_msg or "(空)")

    # 关键：不能留下能骗过缓存的半截文件
    left = []
    for root, _, files in os.walk(out):
        for f in files:
            p = os.path.join(root, f)
            if f.endswith(".mzML"):
                left.append((f, os.path.getsize(p)))
    ok("取消后没有残留 .mzML", not left, str(left))
    d.close()
    shutil.rmtree(out, ignore_errors=True)


def test_fail_real(app):
    """给一个不是质谱的文件，必须报出可读的失败信息而不是崩。"""
    print("\n[3] 真实转换：失败")
    import spectra
    bad = os.path.join(HERE, "_shots", "_not_a_ms_file.raw")
    with open(bad, "wb") as f:
        f.write(b"this is not a mass spec file\n" * 100)

    d = A.ConvertProgressDialog(bad)
    d.setStyleSheet(A.MainWindow._dialog_style())
    d.show()
    worker = A.ConvertWorker(bad, msconvert=spectra.find_msconvert(),
                             out_dir=os.path.join(spectra.convert_root(), "bad_test"))
    worker.tick.connect(d.on_tick)
    worker.ok.connect(d.on_ok)
    worker.fail.connect(d.on_fail)
    worker.start()

    t0 = time.monotonic()
    while worker.isRunning() and time.monotonic() - t0 < 120:
        QApplication.processEvents()
        pump(80)
    pump(400)

    ok("失败时界面切到失败态", d.title.text() == "转换失败", d.title.text())
    ok("失败原因非空", bool(d.failed_msg), (d.failed_msg or "")[:80])
    ok("失败时不显示进度条", not d.bar.isVisible())
    d.grab().save(os.path.join(SHOTS, "e2e_failed.png"))
    d.close()
    try:
        os.remove(bad)
    except OSError:
        pass


# ══ ② 流程串联：拿到的路径对不对 ══════════════════════════════════

# ══ ③ 对话框状态机：改输出位置必须「能选」 ═════════════════════════

def test_dialog_state(app):
    """改了输出位置，按钮含义必须跟着变（2026-12-24 泰哥反馈的 bug）。

    🚨 这个测试守的是什么
    --------------------
    第一版把「已经转换过了」做成了窗口的固定状态：一进来就改标题、
    把按钮改成「使用这份结果」、占用那栏写「无需占用新空间」。用户随后
    把输出位置改成别的目录，界面**毫无反应** —— 按钮还是「使用这份结果」，
    点了就用旧缓存，新目录被完全忽略。用户的原话是「为啥这里不让选」。

    根因：把「有缓存」当成文件的属性，其实它是「**这个输出目录里**有没有
    成品」的属性。换目录就是要转。

    所以这个测试专门盯住「换目录 → 必须变回可转换」这条，以及
    「换回来 → 变回可直接用」这条反向路径。只测正向不够 ——
    状态机漏掉任何一条边都会让用户看到对不上的按钮。
    """
    print("\n[5] 对话框状态：改输出位置")
    import shutil
    import spectra

    css = A.MainWindow._dialog_style()
    cached = spectra.cached_readable(RAW)
    have_cache = bool(cached)

    # 造一个干净的空目录当作「用户想去的新位置」
    newdir = os.path.join(spectra.convert_root(), "state_test_newdir")
    shutil.rmtree(newdir, ignore_errors=True)
    os.makedirs(newdir, exist_ok=True)

    d = A.RawConvertDialog(RAW)
    d.setStyleSheet(css)
    if have_cache:
        d.mark_cached(cached)
    pump(100)
    ok("有缓存时默认给「使用这份结果」",
       (not have_cache) or d.go.text() == "使用这份结果", d.go.text())

    # 核心：改到空目录
    d.out_edit.setText(newdir)
    pump(100)
    ok("改到空目录后按钮变成「开始转换」", d.go.text() == "开始转换", d.go.text())
    ok("改到空目录后标题回到「要先转换」",
       "先转换" in d.head.text(), d.head.text())
    ok("这时给出「用上次的结果」捷径",
       (not have_cache) or not d.use_btn.isHidden(),
       "显示" if not d.use_btn.isHidden() else "隐藏")
    ok("提示条是蓝色（旧结果在别处）",
       (not have_cache) or d.cached_lbl.objectName() == "dlgInfo",
       d.cached_lbl.objectName())

    # 反向：改回原目录必须自己变回来
    if have_cache:
        d.out_edit.setText(os.path.dirname(cached))
        pump(100)
        ok("改回原目录后按钮变回「使用这份结果」",
           d.go.text() == "使用这份结果", d.go.text())
        ok("改回原目录后提示条变回绿色",
           d.cached_lbl.objectName() == "dlgCached", d.cached_lbl.objectName())

    # 点「开始转换」时必须明确告诉调用方「要转」，而不是偷偷走缓存
    d.out_edit.setText(newdir)
    pump(100)
    d._on_go()
    ok("在空目录点确定 = 要转（use_cached 为假）", d.use_cached is False,
       f"use_cached={d.use_cached}")
    ok("result_out_dir 就是用户填的目录",
       os.path.normcase(d.result_out_dir) == os.path.normcase(newdir),
       d.result_out_dir)
    d.close()

    # 「用上次的结果」按钮必须真的能用旧文件
    if have_cache:
        d2 = A.RawConvertDialog(RAW)
        d2.setStyleSheet(css)
        d2.mark_cached(cached)
        d2.out_edit.setText(newdir)
        pump(100)
        d2._on_use_cached()
        ok("点「用上次的结果」= use_cached 为真", d2.use_cached is True)
        ok("它把输出位置填回旧结果所在目录",
           os.path.normcase(d2.result_out_dir)
           == os.path.normcase(os.path.dirname(cached)), d2.result_out_dir)
        d2.close()

    shutil.rmtree(newdir, ignore_errors=True)


def test_file_label(app):
    """顶部文件名标签：不能截断，也不能把样品和空白显示成同一个名字。

    🚨 这个测试守的是什么（2026-12-25）
    --------------------------------
    加了空白通道之后，顶部有两行文件标签。两个问题都是实测出来的：

    ① 「未选文件（只按质量推断）」字宽 144px，标签固定 140px ——
       末尾两个字符被裁掉，界面上那句话看着像没写完。
    ② 中间截断把样品和空白的**唯一区别**截掉了。同批次的文件名
       两头都一样（批次头 + 极性尾），只差中间一小段：
           009-D1B-A3-RA187_QC-1_POS.mzML
           009-D1B-A3-RA187_Blk_01_POS.mzML
       两者都显示成「009-D1B-A3-RA…1_POS.mzML」，用户会以为
       选了两份同样的文件 —— 而这两份恰恰是要互相比对的。
    """
    from PySide6.QtWidgets import QLabel

    win = A.MainWindow()
    win.show()
    app.processEvents()

    # ① 占位文本必须放得下
    for tag, lab in (("样品", win.file_label), ("空白", win.blank_label)):
        txt = lab.text()
        need = lab.fontMetrics().horizontalAdvance(txt)
        ok(f"{tag}标签的占位文字没被截断",
           need <= lab.width(),
           f"字宽 {need}px / 标签 {lab.width()}px")

    # ② 样品和空白必须显示成不同的名字
    name_lab = QLabel()
    A._show_name(name_lab, "009-D1B-A3-RA187_QC-1_POS.mzML",
                 "009-D1B-A3-RA187_QC-1_POS.mzML", "")
    sample_shown = name_lab.text()
    A._show_name(name_lab, "009-D1B-A3-RA187_Blk_01_POS.mzML",
                 "009-D1B-A3-RA187_Blk_01_POS.mzML", "")
    blank_shown = name_lab.text()

    ok("样品和空白的标签显示得不一样",
       sample_shown != blank_shown,
       f"样品「{sample_shown}」／空白「{blank_shown}」")
    ok("样品标签里还看得出 QC",
       "QC" in sample_shown.upper() or "qc" in sample_shown.lower(),
       sample_shown)
    ok("空白标签里还看得出 Blk",
       "blk" in blank_shown.lower() or "ulk" in blank_shown.lower(),
       blank_shown)
    ok("截断后的长度不超过 24 字符",
       len(sample_shown) <= 24 and len(blank_shown) <= 24,
       f"{len(sample_shown)} / {len(blank_shown)}")

    # ③ 短文件名不该被截
    A._show_name(name_lab, "a.mzML", "a.mzML", "")
    ok("短文件名原样显示", name_lab.text() == "a.mzML", name_lab.text())

    win.close()


def test_flow_wiring(app):
    """把两个对话框换成自动确认的替身，验证最终传给索引的是 mzML。"""
    print("\n[4] 流程串联：确认框 → 转换 → 索引")

    import spectra
    # 清掉缓存，逼它真转
    old = spectra.cached_readable(RAW)
    if old and os.path.exists(old):
        os.remove(old)

    seen = {}

    class FakeConfirm:
        """替身：记录被问到的内容，直接返回「确定」。"""
        def __init__(self, src, parent=None):
            seen["asked_src"] = src
            self.ok_clicked = True
            self.use_cached = False       # 点了「开始转换」，不是「用上次的」
            self.result_msconvert = spectra.find_msconvert()
            self.result_out_dir = spectra.default_convert_dir(src)
            self.remember = False
            seen["out_dir"] = self.result_out_dir

        def exec(self):
            return QDialog.Accepted

    class FakeProgress:
        """替身：不等真转换，直接把活干完。"""
        def __init__(self, src, parent=None):
            seen["progress_src"] = src
            self.done_ok = False
            self.failed_msg = ""

        def start(self, worker):
            seen["worker"] = worker
            worker.run()          # 同步跑完，省得再等事件循环
            self.done_ok = True

    real_confirm, real_progress = A.RawConvertDialog, A.ConvertProgressDialog
    A.RawConvertDialog, A.ConvertProgressDialog = FakeConfirm, FakeProgress
    try:
        w = A.MainWindow()
        w.show()
        # 骗过文件选择框
        A.QFileDialog.getOpenFileName = staticmethod(lambda *a, **k: (RAW, ""))
        w._on_pick_file()
        pump(300)

        ok("确认框收到了 .raw 源路径", seen.get("asked_src") == RAW,
           os.path.basename(seen.get("asked_src") or ""))
        ok("file_path 保留原始 .raw", (w.file_path or "").endswith(".raw"),
           os.path.basename(w.file_path or ""))
        rd = getattr(w, "readable_path", "")
        ok("readable_path 是转换后的 mzML", rd.lower().endswith(".mzml"),
           os.path.basename(rd))
        ok("mzML 真的存在", os.path.exists(rd), rd)

        # 用 readable_path 分析，不能再触发一次转换
        # ⚠️ 判据不是「耗时」，而是「转换函数有没有被调用」（2026-12-24）
        # 一开始用「<13s」当判据，结果实际 26s 就报了失败 —— 但 26s 里
        # 大部分是正常建索引（MS1 一千张 + MS2 九千张），跟重复转换无关。
        # 时间阈值在不同机器、不同文件上根本不可比，只能当参考。
        # 直接监听 _run_msconvert 有没有被调，是确定性的判据。
        import solve
        import spectra as _sp
        calls = []
        real_run = _sp._run_msconvert
        _sp._run_msconvert = lambda *a, **k: (calls.append(1), real_run(*a, **k))[1]
        try:
            t0 = time.monotonic()
            res = solve.solve_from_file(217.0380, rd, "POS", ppm=5)
            dt = time.monotonic() - t0
        finally:
            _sp._run_msconvert = real_run
        ok("能正常分析出结果", bool(res.get("top_formula")),
           f"{res.get('top_formula')} 用时 {dt:.1f}s")
        ok("分析过程中没有重复转换", not calls,
           f"msconvert 被调用 {len(calls)} 次")

        # 再选一次同一个文件：弹窗会认出「这个目录里已经有成品」，不再转换
        w2 = A.MainWindow()
        w2.show()
        seen.clear()
        w2._on_pick_file()
        pump(200)
        ok("第二次选同一文件不再转换", "progress_src" not in seen,
           "弹窗后直接用了缓存" if "progress_src" not in seen else "又转了一遍")
        # 替身不会自己判断状态，所以这里查它被问到的输出目录里有没有成品 ——
        # 真实对话框正是靠这个判断决定按钮叫「开始转换」还是「使用这份结果」
        _od = seen.get("out_dir") or ""
        _tgt = os.path.join(_od, os.path.splitext(os.path.basename(RAW))[0] + ".mzML")
        ok("第二次的输出目录里已有成品", os.path.exists(_tgt),
           os.path.basename(_od))

        w.close()
        w2.close()
    finally:
        A.RawConvertDialog, A.ConvertProgressDialog = real_confirm, real_progress


def main():
    app = QApplication(sys.argv)
    f = app.font()
    f.setFamily("Microsoft YaHei UI")
    app.setFont(f)

    test_progress_real(app)
    test_cancel_real(app)
    test_fail_real(app)
    test_flow_wiring(app)
    test_dialog_state(app)
    test_file_label(app)

    fails = [n for n, good, _ in results if not good]
    print("\n" + "=" * 60)
    if fails:
        print(f"失败 {len(fails)} 项：{'、'.join(fails)}")
        return 1
    print(f"全部 {len(results)} 项通过")
    return 0


if __name__ == "__main__":
    sys.exit(main())
