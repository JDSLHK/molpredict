"""重新拍「转换 .raw」对话框的三张截图，让路径里不出现本机用户名。

为什么要重拍
============
07 / 09 / 10 三张图里显示了程序自动生成的临时目录，那串路径里带着
开发机用户名和 AppData 一长串。公开仓库的截图不该出现个人名字。

怎么做到
========
不改图、不 P 字。直接给对话框喂一个**真实的短目录**（C:\\mp\\cache），
让它按真实逻辑渲染，再真的 grab() 下来 —— 图上每个像素都是程序自己画的。

三张图对应的三个状态：
  07 有旧结果在别处  -> 「上次在别的位置转换过」
  09 没找到 msconvert -> 黄色警告 + 浏览按钮
  10 输出位置已有成品 -> 绿色提示 + 「使用这份结果」

前置条件：得有 testdata/Blk_01_POS.raw，且它已经转换过一次
（`python test_convert_ui.py` 会顺手转过）。脚本要拿那份 mzML 当素材。

跑法：
    python _shoot_convert.py
"""
import os
import shutil
import sys

os.environ.pop("QT_QPA_PLATFORM", None)

from PySide6.QtWidgets import QApplication

import app as A
import spectra

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "docs", "screenshots")
RAW = os.path.join(HERE, "testdata", "Blk_01_POS.raw")

# 演示用的短路径。摆在 C 盘根下一个两层的目录里，
# 一眼能看懂是「临时转换结果」，又短到不会换行。
DEMO_ROOT = "C:\\mp"
DEMO_CACHE = os.path.join(DEMO_ROOT, "cache")
DEMO_OUT = os.path.join(DEMO_ROOT, "out")

# ⚠️ 子目录名不能自己编（2026-12-25）
# cached_readable() 是用 _convert_dir_for(src) 算出来的 —— 名字里的 16 位
# 是「绝对路径+大小+mtime」的 sha1 前 16 位。手写一个 "Blk_01_POS_demo"
# 放在那儿，程序根本不会去那个目录找，07 就退化成「什么缓存都没有」。
# 所以这里把 convert_root 指向演示目录后，直接问 spectra 要真实子目录名。
DEMO_SUB = ""  # 运行时由 spectra._convert_dir_for(RAW) 填


def shoot(dlg, name):
    """把对话框画出来、等布局稳定，再抓。"""
    dlg.adjustSize()
    dlg.show()
    for _ in range(6):
        QApplication.processEvents()
    path = os.path.join(OUT, name)
    dlg.grab().save(path)
    print("  写出 %s（%d 字节）" % (name, os.path.getsize(path)))
    dlg.close()


def main():
    app = QApplication.instance() or QApplication(sys.argv)

    if not os.path.isfile(RAW):
        raise SystemExit("缺 %s，没法拍" % RAW)

    # ⚠️ 先取真实缓存，再改 convert_root（2026-12-25）
    # 反过来的话 cached_readable() 会去演示目录里找，那个目录刚建还是空的，
    # 必然返回空串、直接报「没有现成的 mzML」—— 在没缓存的新机器上必踩。
    real_cache = spectra.cached_readable(RAW)
    if not real_cache or not os.path.isfile(real_cache):
        raise SystemExit(
            "没有现成的 mzML 可复制。先跑一次 `python test_convert_ui.py`，\n"
            "它会把 %s 真转一遍，转好的结果就能拿来拍图。" % os.path.basename(RAW)
        )

    # 让 spectra 的「默认缓存根」指向演示目录，
    # 这样对话框自己算出来的路径就是短的 —— 不是我们把文字塞进去。
    orig_root = spectra.convert_root
    spectra.convert_root = lambda: DEMO_CACHE

    try:
        # ── 准备演示用的真实文件 ──
        # 07 要演示「别处有旧结果」，靠的就是这个目录里真有 mzML；
        # 每次跑都保证它在，否则 07 会退化成「什么缓存都没有」的普通状态。
        # 目录名直接用程序自己算的那个，不能手写。
        demo_dir = spectra._convert_dir_for(RAW)
        os.makedirs(demo_dir, exist_ok=True)
        demo_mzml = os.path.join(demo_dir, "Blk_01_POS.mzML")
        if not os.path.isfile(demo_mzml):
            shutil.copyfile(real_cache, demo_mzml)
            print("  备好演示文件 %s" % demo_mzml)
        else:
            print("  复用已有演示文件 %s" % demo_mzml)

        # 07 的「当前输出位置」必须是空目录，才能触发「旧结果在别处」。
        # 每次都清掉，防止上一轮遗留的 mzML 把它变成「已转换好」。
        os.makedirs(DEMO_OUT, exist_ok=True)
        for f in os.listdir(DEMO_OUT):
            if f.lower().endswith((".mzml", ".mzxml")):
                os.remove(os.path.join(DEMO_OUT, f))
                print("  清掉旧文件 %s" % f)

        os.makedirs(DEMO_OUT, exist_ok=True)

        # ── 07：别处有旧结果 ──
        print("\n[07] 旧结果在别处")
        d = A.RawConvertDialog(RAW)
        d.setStyleSheet(A.MainWindow._dialog_style())
        d.msc_edit.setText(spectra.find_msconvert())
        d.out_edit.setText(DEMO_OUT)          # 当前输出位置：空目录
        d._refresh_state()
        shoot(d, "07_convert_confirm.png")

        # ── 09：没找到 msconvert ──
        # 输出位置必须是**空目录**：否则 _refresh_state 先判「已就绪」，
        # 标题会变成「已经转换好了」，跟要演示的「缺工具」矛盾。
        print("\n[09] 缺 msconvert")
        empty_dir = os.path.join(DEMO_ROOT, "out")
        os.makedirs(empty_dir, exist_ok=True)
        d = A.RawConvertDialog(RAW)
        d.setStyleSheet(A.MainWindow._dialog_style())
        d.msc_edit.setText("")                # 空 = 没找到
        d.out_edit.setText(empty_dir)
        d._refresh_state()
        shoot(d, "09_convert_missing.png")

        # ── 10：输出位置里已经有成品 ──
        print("\n[10] 已转换好")
        d = A.RawConvertDialog(RAW)
        d.setStyleSheet(A.MainWindow._dialog_style())
        d.msc_edit.setText(spectra.find_msconvert())
        d.out_edit.setText(demo_dir)          # 这个目录里就有 mzML
        d._refresh_state()
        # 清掉光标，免得截图里输入框有个闪烁的竖线
        d.msc_edit.setCursorPosition(0)
        d.setFocus()
        shoot(d, "10_convert_cached.png")

    finally:
        spectra.convert_root = orig_root

    print("\n完成。三张图都在 %s" % OUT)


if __name__ == "__main__":
    main()
