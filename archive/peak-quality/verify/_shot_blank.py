"""离屏渲染污染卡片，检查「有空白 / 没空白」两套说法的版面。

⚠️ 坑（2026-12-24 踩过两次，别再犯）：
  ① QT_QPA_PLATFORM 必须是 windows，offscreen 下中文全是方块
  ② **不要进 app.exec()**，会永久挂起。用 processEvents() 循环抽干队列。
     第一版进了 exec()，脚本卡了 4 分钟没出图，进程还得手工 kill。
"""
import sys

from PySide6.QtWidgets import QApplication

import app as A


def pump(qapp, times=12):
    for _ in range(times):
        qapp.processEvents()


def fake_res(mz, verdict, reasons, shape_extra=None, full_rt=False,
             blank=None, blank_title=None, evidence="inferred"):
    shape = {"med_ratio": 0.025, "above10": 0.24, "rt_frac": 1.0,
             "detect_rate": 0.98, "peak_pos": 0.42, "w50": 1.2,
             "w50_frac": 0.10, "w10": 2.7, "w10_frac": 0.23,
             "edge_frac": 0.005, "edge_level": 1.8e6, "imax": 1.79e9,
             "n_scans": 980}
    if shape_extra:
        shape.update(shape_extra)
    return {
        "query": {"mz": mz, "polarity": "POS", "adduct": "[M+H]+", "ppm": 5.0},
        "_pollution": {
            "mz": mz, "verdict": verdict, "score": 34.0,
            "confidence": "medium", "reasons": reasons, "shape": shape,
            "gradient_like": False, "too_wide": False, "full_rt": full_rt,
            "lib_hit": None, "lib_all": [], "series": [],
            "eic": {"n_scans": 980, "n_hit": 960, "rt_min": 0.0,
                    "rt_max": 12.0, "rt_span": 12.0, "int_max": 1.79e9,
                    "rt_at_max": 5.0, "tol_da": 0.0007},
            "blank": blank, "blank_title": blank_title,
            "evidence": evidence,
        },
    }


def shot(qapp, win, name):
    pump(qapp)
    win.repaint()
    pump(qapp, 6)
    win.grab().save(name)
    print("saved", name)


def main():
    qapp = QApplication(sys.argv)
    win = A.MainWindow()
    win.resize(1280, 860)
    win.show()
    win.mz_edit.setText("114.0662")
    pump(qapp)

    # ① 有空白、空白里没有（overturn）
    r1 = fake_res(
        114.0662, "suspect",
        [
            "对比过空白进样：同一个 m/z 在空白里**没有**贯穿（两端只有 1.7e+05，"
            "空白里的最大信号 5.4e+05）。如果它是系统背景，空白里本该也有 —— 但它没有。",
            "这说明这个信号只在有样品的时候才出现，来源更可能在样品一侧："
            "高丰度成分造成的平坦基线、基质里持续流出的物质，"
            "或者基质效应把某段基线整体抬了起来。⚠ 但这不等于它是干净的峰 —— "
            "它仍然不依赖色谱保留，定量同样要小心。",
            "这个信号贯穿了整条梯度：98% 的扫描都能测到它，"
            "连梯度的首尾都还有 1.8e+06 的响应，但干扰库里没有能对上的条目。",
            "化合物要在色谱柱上保留才会被洗脱，它的信号只能出现在一段有限的时间窗里。"
            "首尾都有响应，说明这个信号**不依赖保留行为**。",
            "⚠ 注意：背景和真实化合物可能叠在**同一个 m/z** 上。",
        ],
        full_rt=True,
        blank={"state": "overturn", "sample_full_rt": True,
               "blank_full_rt": False, "sample_level": 1.8e6,
               "blank_level": 1.7e5, "blank_imax": 5.4e5,
               "blank_detect": 0.31, "path": "Blk_01_POS.mzML"},
        blank_title="? 空白里没有这个信号",
        evidence="measured")
    win._render_pollution(r1)
    shot(qapp, win, "_shot_blank_overturn.png")

    # ② 有空白、空白里也有（confirm）
    r2 = fake_res(
        102.1280, "pollute",
        [
            "对比过空白进样：同一个 m/z 在空白里也贯穿了整条梯度"
            "（100% 的扫描测得到，两端还有 1.4e+07 的响应）。"
            "样品里是 4.9e+06 —— 这个信号**不依赖样品就存在**。",
            "空白里没有样品，同一个位置照样有信号，"
            "说明它来自流动相、管路或进样系统，不是样品成分。"
            "定量时这个 m/z 的峰面积里含有这部分背景。",
            "这个信号贯穿了整条梯度：78% 的扫描都能测到它，"
            "连梯度的首尾都还有 4.9e+06 的响应，m/z 还对上了干扰库里的「TEA」。",
            "化合物要在色谱柱上保留才会被洗脱，它的信号只能出现在一段有限的时间窗里。"
            "首尾都有响应，说明这个信号**不依赖保留行为**。",
            "⚠ 注意：背景和真实化合物可能叠在**同一个 m/z** 上。",
        ],
        full_rt=True,
        blank={"state": "confirm", "sample_full_rt": True,
               "blank_full_rt": True, "sample_level": 4.9e6,
               "blank_level": 1.4e7, "blank_imax": 3.0e9,
               "blank_detect": 1.0, "path": "Blk_01_POS.mzML"},
        blank_title="⚠ 空白里也有这个信号，确认为背景",
        evidence="measured")
    r2["_pollution"]["lib_hit"] = {"name": "TEA", "alts": ["TEA·三乙胺"]}
    win._render_pollution(r2)
    shot(qapp, win, "_shot_blank_confirm.png")

    # ③ 没空白（退回形状推断）—— 确认文案里没有「对比过空白」
    r3 = fake_res(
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
    shot(qapp, win, "_shot_no_blank.png")

    # ④ 空白条件不一致（incomparable）—— 本轮真实踩到的场景
    r4 = fake_res(
        114.0662, "suspect",
        [
            "这个信号贯穿了整条梯度：98% 的扫描都能测到它，"
            "连梯度的首尾都还有 1.8e+06 的响应，但干扰库里没有能对上的条目。",
            "化合物要在色谱柱上保留才会被洗脱，它的信号只能出现在一段有限的时间窗里。"
            "首尾都有响应，说明这个信号**不依赖保留行为** —— "
            "更可能是流动相、管路或进样溶剂带来的背景，而不是样品成分。",
            "⚠ 注意：背景和真实化合物可能叠在**同一个 m/z** 上。"
            "如果你已确认这个 m/z 是某个代谢物，这条警示说的是它**下面还压着"
            "一条背景基线**，不是否定那个鉴定结果 —— 但定量时会受影响。",
            "建议查一张**同一批次、同一方法**采集的空白："
            "如果那张空白的同一位置也有这个信号，就能确认是背景。",
            "⚠ 这份空白用不上：梯度长度不同：样品 12.00 min，空白 9.49 min"
            "（差 21%）。看起来样品和空白不是在同一套色谱条件下采集的 —— "
            "那「空白里有没有这个信号」就答不准，因为差异可能来自方法本身，"
            "而不是背景。",
            "这次的空白比对**不作数**，结论仍然只按峰形判断。"
            "请换一张同一批次、同一方法采集的空白再比。",
        ],
        full_rt=True,
        blank={"state": "incomparable", "sample_full_rt": True,
               "blank_full_rt": True, "sample_level": 1.8e6,
               "blank_level": 1.7e5, "blank_imax": 5.4e5,
               "blank_detect": 0.31, "path": "Blk_01_POS.mzML",
               "compat": {"ok": False, "span_diff": 0.209,
                          "reasons": ["梯度长度不同：样品 12.00 min，"
                                      "空白 9.49 min（差 21%）"]}},
        evidence="inferred")
    win._render_pollution(r4)
    shot(qapp, win, "_shot_blank_incomparable.png")


if __name__ == "__main__":
    main()
