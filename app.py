"""MolPredict —— 分子式预测（界面）

设计原则（泰哥 2026-12-22 定）
----------------------------
1. **输入就三样**：m/z、POS/NEG、可选文件。别的不许占地方。
2. **结论一眼看到**：Top1 分子式 + 可信度，大字，不用找。
3. **依据必须能查**：点候选能看它的同位素理论值、看碎片能不能解释。
   只给结论不给依据，等于让人盲信 —— 这是这个软件最不该做的事。
4. **程序不许卡**：所有分析在后台线程。冷启动要读文件索引，得让用户知道在等什么。

跑法
----
    python app.py
"""

from __future__ import annotations

import os
import sys
import time
import traceback

from PySide6.QtCore import Qt, QThread, Signal, QRect, QRectF, QSettings, QTimer
from PySide6.QtGui import (QColor, QFont, QPainter, QPen, QBrush, QFontDatabase,
                           QFontMetrics)
from PySide6.QtWidgets import (
    QApplication, QMainWindow, QWidget, QVBoxLayout, QHBoxLayout,
    QGridLayout,
    QLabel, QLineEdit, QPushButton, QRadioButton, QButtonGroup,
    QComboBox, QTableWidget, QTableWidgetItem, QHeaderView,
    QTabWidget, QTextEdit, QFileDialog, QFrame, QSplitter,
    QScrollArea, QSizePolicy, QAbstractItemView, QToolButton,
    QDialog, QProgressBar, QCheckBox, QMessageBox,
)

import solve as solver
import core
import compound_name


# ── 配色（浅色，跟泰哥其他工具一致）──────────────────────────────
BG        = "#f1f5f9"
CARD      = "#ffffff"
BORDER    = "#e2e8f0"
TEXT      = "#0f172a"
MUTED     = "#64748b"
PRIMARY   = "#2563eb"
PRIMARY_D = "#1d4ed8"

C_HIGH    = "#15803d"
C_MED     = "#a16207"
C_LOW     = "#b91c1c"
C_HIGH_BG = "#dcfce7"
C_MED_BG  = "#fef9c3"
C_LOW_BG  = "#fee2e2"

RELIABILITY_LABEL = {"high": "高可信", "medium": "中等", "low": "低可信"}
RELIABILITY_COLOR = {"high": C_HIGH, "medium": C_MED, "low": C_LOW}
RELIABILITY_BG    = {"high": C_HIGH_BG, "medium": C_MED_BG, "low": C_LOW_BG}

# 污染诊断卡片的配色与标题（2026-12-24）
# 四档的用色刻意和「可信度」区分开：
#   污染    橙红（警示，但不是错误红 —— 这不是程序出错，是数据本身脏）
#   可疑    琥珀（提醒看一眼，不必紧张）
#   死体积  蓝灰（不是"脏"，是"位置不对"，性质不同，用不同颜色）
#   正常    绿（可以放心往下看分子式）
# 标题不用「污染 / 非污染」这种二元说法，因为判定本来就有不确定档。
POLLUTE_STYLE = {
    "pollution": ("#c2410c", "#fff7ed", "⚠ 这个峰可能是背景污染"),
    "suspect":   ("#a16207", "#fffbeb", "? 这个峰有些可疑"),
    "early":     ("#1d4ed8", "#eff6ff", "↓ 这个峰可能没在柱上保留"),
    "pass":      ("#15803d", "#f0fdf4", "✓ 不像背景污染"),
}

FONT_UI   = "Microsoft YaHei UI"
FONT_MONO = "Consolas"


def _show_name(label, path: str, readable: str, placeholder: str,
               width: int = 24):
    """把文件名塞进顶部那个窄标签，过长就中间截断。

    ⚠️ 为什么截**中间**而不是尾部（2026-12-25）
    ------------------------------------
    采集软件给的文件名往往前段是批次、后段才是关键信息：
        「009-D1B-A3-RA187_QC_1_POS.mzML」
    截尾部会剩下「009-D1B-A3-RA187_QC…」，看不出是 POS 还是 NEG；
    截中间能同时保住批次头和极性尾。LC-MS 数据一份文件动辄几十个
    字符，这里只能取最省地方又最可辨认的截法。

    🚨 双通道下还要保住「样品 vs 空白」的差别（2026-12-25）
    ------------------------------------------------
    上面那个截法在**单通道**时够用，但加了空白通道就出问题了 ——
    同批次的样品和空白文件名只差中间一小段：
        009-D1B-A3-RA187_QC-1_POS.mzML
        009-D1B-A3-RA187_Blk_01_POS.mzML
    两头都一样（批次头 + 极性尾），截中间正好把唯一的区别
    （QC-1 / Blk_01）截掉，两个标签显示成同一个字符串。
    用户会以为选了两个同样的文件，而这两份恰恰是要对比的。

    所以改成：中间截断之后如果丢了区别，就退化成「尾部保留」——
    尾部能保住 QC-1 / Blk_01 这种真正的区分段。
    """
    name = os.path.basename(path)
    if len(name) > width:
        keep = width - 1
        head = keep // 2 + 2
        tail = keep - head
        mid = name[:head] + "…" + (name[-tail:] if tail > 0 else "")
        # 中间截断把原名的「中段」整段丢了。这里判断：如果中段里含有
        # 区分性片段（样品/空白文件名通常只在这一段不同），就改用
        # 保留尾部的截法 —— 尾部至少能留下 QC-1 / Blk_01 这类词。
        dropped = name[head:len(name) - tail] if tail > 0 else name[head:]
        _markers = ("qc", "blk", "blank", "sample", "std", "mix", "pool")
        if any(m in dropped.lower() for m in _markers) and tail > 0:
            # 保留 3 字符批次头（「009」），够认出是哪一批，
            # 剩下的宽度全给尾部 —— 区分段（QC-1 / Blk_01）在尾部。
            name = name[:3] + "…" + name[-(width - 4):]
        else:
            name = mid
    label.setText(name)
    label.setToolTip(
        path if readable == path
        else f"{path}\n（读取的是转换后的 {os.path.basename(readable)}）"
    )


# ── 后台线程：分析 ────────────────────────────────────────────────
class AnalyzeWorker(QThread):
    done = Signal(dict)
    failed = Signal(str)
    # 分阶段报给状态栏。污染诊断要再扫一遍 MS1（提 EIC），
    # 这一趟在成熟数据上也要 1~3 秒，不给提示用户会以为卡住了。
    stage = Signal(str)

    def __init__(self, mz, path, polarity, adduct, ppm, blank_path=""):
        super().__init__()
        self.mz = mz
        self.path = path
        self.polarity = polarity
        self.adduct = adduct
        self.ppm = ppm
        # 空白通道（2026-12-25）。空串 = 没给空白，诊断只做形状推断。
        self.blank_path = blank_path

    def run(self):
        try:
            if self.path:
                res = solver.solve_from_file(
                    self.mz, self.path, self.polarity,
                    adduct=self.adduct, ppm=self.ppm,
                )
            else:
                # 没文件：只按质量推断。加合物为 None 时用默认
                res = solver.solve(
                    self.mz, self.polarity,
                    adduct=self.adduct, ppm=self.ppm,
                )

            # ── 污染诊断（2026-12-24）───────────────────────────────
            # 🚨 为什么放在分子式推完之后、交给界面之前
            # --------------------------------------------
            # 诊断要独立地扫一遍 MS1 把 EIC 提出来，和推分子式
            # 用的是同一份索引但不同的问题：推分子式问「最强那一针
            # 的精确质量是多少」，诊断问「这个 m/z 在整条时间轴上
            # 怎么分布」。两件事没有依赖，串行只是为了不抢内存。
            #
            # ⚠️ 失败必须吞掉，不能连累主结果。
            # 污染诊断是「附加情报」，不是「必需工序」——
            # 提取 EIC 在极少数文件上可能失败（比如一张 MS1 都没有），
            # 那种情况下用户还是该看到分子式候选，只是少一张卡片。
            if self.path:
                try:
                    import pollution
                    self.stage.emit(f"正在检查 m/z {self.mz:.4f} 是不是背景污染…")
                    res["_pollution"] = pollution.diagnose(
                        self.path, self.mz, mode=self.polarity,
                        blank_path=self.blank_path,
                        progress=lambda frac, text: self.stage.emit(text),
                    )
                except Exception:
                    res["_pollution"] = None

            self.done.emit(res)
        except Exception:
            self.failed.emit(traceback.format_exc())


class IndexWarmer(QThread):
    """选完文件就偷偷把索引读进内存，等用户点分析时秒回。"""
    ready = Signal(int)      # MS1 张数
    failed = Signal(str)

    def __init__(self, path):
        super().__init__()
        self.path = path

    def run(self):
        try:
            import spectra
            idx = spectra.get_ms1_index(self.path)
            self.ready.emit(len(idx))
        except Exception as e:
            self.failed.emit(str(e))


class ConvertWorker(QThread):
    """把 .raw 转成 mzML，边转边报进度。

    为什么要单独一个线程而不是让 AnalyzeWorker 顺手转：
    转换要 7 秒到几分钟，这段时间界面必须有进度条和取消按钮，
    而且转完之后还要接着索引、分析 —— 分成两步用户才看得懂
    现在到底卡在哪一步。

    信号说明：
      tick(fraction, text)  fraction < 0 表示进度算不出来（不确定态）
      ok(readable_path)     转换完成，给出可读文件路径
      fail(message)         失败/取消
    """
    tick = Signal(float, str)
    ok = Signal(str)
    fail = Signal(str)

    def __init__(self, path, msconvert="", out_dir="", force=False):
        super().__init__()
        self.path = path
        self.msconvert = msconvert
        self.out_dir = out_dir
        self.force = force
        self._stop = False

    def cancel(self):
        self._stop = True

    def run(self):
        try:
            import spectra
            # 用户手动指定的路径要记到模块级，后续 solve.py 深处的
            # ensure_readable 才不会又退回自动查找、给出另一个 msconvert
            if self.msconvert:
                spectra.set_msconvert_override(self.msconvert)

            def prog(frac, text):
                # spectra 里用 None 表示不确定；Qt 的 Signal(float) 不能收 None
                self.tick.emit(-1.0 if frac is None else float(frac), text)

            out = spectra.ensure_readable(
                self.path,
                progress=prog,
                msconvert=self.msconvert or None,
                out_dir=self.out_dir or None,
                force=self.force,
                should_stop=lambda: self._stop,
            )
            self.ok.emit(out)
        except Exception as e:
            self.fail.emit(str(e) or e.__class__.__name__)



# ── 小工具：让自动换行的 QLabel 拿到正确高度 ────────────────────
def _esc(s):
    """HTML 转义。

    ⚠️ 必须做：QLabel 的 setText 会自动识别富文本（只要字符串里有 <tag>），
    化合物名里出现 `<` `>` `&` 时（罕见但可能，比如带立体化学的
    `(3R,4S)-...` 不会有问题，但 `&` 在 `N&N` 这类缩写里会出现），
    不转义就会被当成标签的一部分吞掉。
    """
    return (str(s).replace("&", "&amp;").replace("<", "&lt;")
            .replace(">", "&gt;"))


def _md_bold(html: str) -> str:
    """把理由文字里的 **重点** 转成 <b>。

    🚨 为什么需要这个（2026-12-25 截图发现）
    ------------------------------------
    pollution.py 里的理由文案是照着 README / 变更日志的写法写的，
    用 `**不依赖保留行为**` 标重点 —— 那在 Markdown 里是对的，
    但 QLabel 只认 HTML，于是界面上原样显示了两个星号：
        「说明这个信号**不依赖保留行为**」

    「背景和真峰可能叠在**同一个 m/z** 上」这句尤其明显，
    它是这条判据的根本局限，本该最醒目，结果变成了符号噪音。

    两条出路：改 pollution.py 的文案（20 多处，且那些文字在
    测试里是按原文匹配的），或者在这里统一转一次。
    选后者：文案模块保持可读的 Markdown，界面负责渲染 ——
    这也是为什么 _selftest 里的措辞断言能直接用中文片段匹配。

    ⚠️ 必须在 _esc 之后调用：先转义 HTML，再把 ** 换成 <b>。
       顺序反了的话，用户数据里的字面 `**` 也会被当成加粗。
    """
    # 成对的 **...** 换成 <b>...</b>，不成对的保持原样（避免吃掉字符）
    parts = html.split("**")
    if len(parts) % 2 == 0:
        return html          # 星号个数是奇数，不成对，不动
    out = [parts[0]]
    for i, seg in enumerate(parts[1:]):
        out.append(("<b>" if i % 2 == 0 else "</b>") + seg)
    return "".join(out)


def fit_wrapped(label):
    """给自动换行的 QLabel 设好它真正需要的最小高度。

    ⚠️ 这个坑踩过（2026-12-22 截图发现文字重叠）
    ------------------------------------------
    QVBoxLayout 给 wordWrap QLabel 分配高度时用的是 heightForWidth，
    但 QLabel.heightForWidth() 对中文的换行点估得偏少 —— 这段提示文字
    实测要 3 行 42px，heightForWidth 只给 28px（2 行）。结果第三行
    画到了卡片外面，正好压在下面的「依据」卡片上。

    sizeHint() 反而是对的（它按理想宽度算行数）。所以这里：
      1. 先 adjustSize() 让 QLabel 自己重算 sizeHint
      2. 把 sizeHint 的高度设成最小高度，布局就压不下去

    调用时机：每次 setText 之后。文本变了高度就得重算。
    """
    label.adjustSize()
    label.setMinimumHeight(label.sizeHint().height())


# ── 自绘：二级谱棒状图 ────────────────────────────────────────────
class SpectrumPlot(QWidget):
    """把 MS2 的碎片画成棒状图，绿色的表示「能被当前分子式解释」。

    为什么自己画不用 matplotlib：同 IsotopeBar —— 省几十 MB 和几秒启动。

    设计要点（2026-12-22 泰哥要求「顺便把二级谱图画一下」）
    ---------------------------------------------------
    1. **横轴从谱里最小 m/z 到母离子**，不固定 0~最大值 ——
       否则碎片全挤在右边一小块，看不清。
    2. **纵轴用相对强度（最强者=100%）**，符合质谱图惯例。
    3. **能解释的碎片画绿、解释不了的画灰**，一眼能看出匹配情况。
       这是这个图唯一比表格强的地方 —— 表格要一行一行读，
       图能一秒告诉你「大部分峰都对上了还是大部分对不上」。
    4. **母离子位置画一条虚线**，让用户知道碎片应该落在哪边。
    5. 峰太多时按强度取前 N 个，否则细线糊成一片。
    """

    def __init__(self):
        super().__init__()
        self.peaks: list[tuple[float, float]] = []
        self.explain: dict[float, bool] = {}
        self.precursor: float | None = None
        self.setMinimumHeight(230)
        self.setSizePolicy(QSizePolicy.Expanding, QSizePolicy.Fixed)

    def set_data(self, peaks, explain_map=None, precursor=None):
        """peaks: [(mz, intensity), ...]；explain_map: {round(mz,4): bool}"""
        self.peaks = list(peaks or [])
        self.explain = explain_map or {}
        self.precursor = precursor
        self.update()

    def paintEvent(self, ev):
        p = QPainter(self)
        p.setRenderHint(QPainter.Antialiasing, True)
        p.setRenderHint(QPainter.TextAntialiasing, True)

        W, H = self.width(), self.height()
        # 上边距要同时放得下「图例」和纵轴 100% 刻度，所以给 38
        pad_l, pad_r, pad_t, pad_b = 52, 40, 38, 34
        w = W - pad_l - pad_r
        h = H - pad_t - pad_b
        if w <= 20 or h <= 20 or not self.peaks:
            p.setPen(QPen(QColor(MUTED)))
            p.setFont(QFont(FONT_UI, 9))
            p.drawText(self.rect(), Qt.AlignCenter, "没有二级谱数据")
            return

        # ── 坐标范围 ──
        mzs = [m for m, _ in self.peaks]
        max_i = max((i for _, i in self.peaks), default=1.0) or 1.0
        x_lo = min(mzs) - 2
        x_hi = max(mzs) + 2
        # 母离子如果比所有碎片都大，把它包含进来（画虚线用）
        if self.precursor and self.precursor > x_hi:
            x_hi = self.precursor + 4
        if x_hi - x_lo < 10:
            x_hi = x_lo + 10

        # 🚨 纵轴必须用平方根压缩，不然弱碎片全贴零线看不见
        # ------------------------------------------------------
        # 第一版直接线性画（2026-12-22 截图发现问题）：
        # 这张谱基峰 86.0965 = 100%，母峰残留 132.1021 = 54%，
        # 而其余 20 多个碎片强度都在 0.1~5%。
        # 线性尺度下，5% 只有 5% 的高度（图上几乎为零），
        # 0.5% 完全看不见 —— 整张图就剩两根高线，其余全是贴地的点。
        #
        # 但质谱图的意义恰恰在**弱碎片**上：强峰往往只有一两个，
        # 结构信息都藏在弱峰里。而且用户看这张图的目的是「哪些碎片
        # 能被解释」，看不清就等于没画。
        #
        # 用 sqrt 压缩：5% → 22% 高度，1% → 10%，0.25% → 5%，都看得见。
        # 同时纵轴刻度标真实百分比（不是 sqrt 值），不骗人。
        def Y(inten):
            return pad_t + h - (inten / max_i) ** 0.5 * h

        def X(mz):
            return pad_l + (mz - x_lo) / (x_hi - x_lo) * w

        # ── 背景网格 + 纵轴刻度 ──
        p.setFont(QFont(FONT_UI, 7))
        # 刻度选 sqrt 后分布均匀的几个真实百分比（标的是真实值，不是 sqrt 值）
        for frac_pct in (0, 1, 4, 9, 25, 49, 100):
            y = Y(frac_pct / 100 * max_i)
            if y < pad_t - 2 or y > pad_t + h + 2:
                continue
            p.setPen(QPen(QColor("#e2e8f0"), 1, Qt.DotLine))
            p.drawLine(pad_l, int(y), pad_l + w, int(y))
            p.setPen(QPen(QColor(MUTED)))
            p.drawText(QRect(0, int(y) - 8, pad_l - 6, 16),
                       Qt.AlignRight | Qt.AlignVCenter, f"{frac_pct}")

        # ── 横轴刻度 ──
        n_tick = 6
        for k in range(n_tick + 1):
            mz = x_lo + (x_hi - x_lo) * k / n_tick
            x = X(mz)
            p.setPen(QPen(QColor("#cbd5e1"), 1))
            p.drawLine(int(x), pad_t + h, int(x), pad_t + h + 4)
            p.setPen(QPen(QColor(MUTED)))
            p.drawText(QRect(int(x) - 28, pad_t + h + 6, 56, 14),
                       Qt.AlignCenter, f"{mz:.0f}")

        # ── 母离子虚线 ──
        if self.precursor and x_lo <= self.precursor <= x_hi:
            xp = X(self.precursor)
            pen = QPen(QColor(PRIMARY), 1, Qt.DashLine)
            p.setPen(pen)
            p.drawLine(int(xp), pad_t, int(xp), pad_t + h)
            p.setFont(QFont(FONT_UI, 7))
            p.setPen(QPen(QColor(PRIMARY)))
            # 虚线基本落在右端，标签右对齐到虚线内侧，永远不会被裁
            p.drawText(QRect(max(2, int(xp) - 96), pad_t - 15, 96, 13),
                       Qt.AlignRight | Qt.AlignVCenter, f"母离子 {self.precursor:.2f}")

        # ── 碎片棒 ──
        # 棒太细会糊，按可用宽度决定线宽
        bar_w = max(1, min(3, int(w / max(len(self.peaks), 1) * 0.6)))
        for mz, inten in self.peaks:
            x = X(mz)
            y = Y(inten)
            ok = self.explain.get(round(mz, 4))
            if ok is True:
                col = QColor(C_HIGH)
            elif ok is False:
                col = QColor("#94a3b8")
            else:
                col = QColor(MUTED)
            p.setPen(QPen(col, 1))
            p.setBrush(QBrush(col))
            p.drawRect(QRectF(x - bar_w / 2, y, bar_w, pad_t + h - y))

        # ── 轴标签 ──
        p.setPen(QPen(QColor(MUTED)))
        p.setFont(QFont(FONT_UI, 8))
        p.drawText(QRect(pad_l, H - 14, 60, 12), Qt.AlignLeft, "m/z")
        p.save()
        p.translate(12, pad_t + h / 2)
        p.rotate(-90)
        p.drawText(QRect(-40, -8, 80, 14), Qt.AlignCenter, "相对强度%")
        p.restore()

        # ── 图例（左上角，避免和右侧的母离子标签打架） ──
        # 用 QFontMetrics 实测字宽来排布，不然不同 DPI/缩放下字会叠在一起
        f_leg = QFont(FONT_UI, 8)
        p.setFont(f_leg)
        fm = QFontMetrics(f_leg)
        lx = pad_l + 4
        ly = 2
        for col, txt in ((C_HIGH, "能解释"), ("#94a3b8", "解释不了"), (MUTED, "未参与打分")):
            p.setPen(QPen(QColor(col), 3))
            p.drawLine(lx, ly + 8, lx + 12, ly + 8)
            p.setPen(QPen(QColor(MUTED)))
            tw = fm.horizontalAdvance(txt)
            p.drawText(QRect(lx + 16, ly, tw + 6, 16),
                       Qt.AlignLeft | Qt.AlignVCenter, txt)
            lx += 16 + tw + 16


# ── 自绘：同位素柱状对比 ──────────────────────────────────────────
class ScoreBoard(QWidget):
    """结论卡里的评分区：一个大分数 + 五星 + 三项小分条。

    🚨 为什么自绘而不是用 QLabel 拼（2026-12-23）
    -----------------------------------------
    「总分 + 星级 + 三项分条」如果用 QLabel 一格一格拼，会有两个问题：
      ① 分条要用 QFrame 设固定宽度模拟进度条，窗口一缩放就错位；
      ② 数字和星星的基线对不齐 —— QLabel 的默认对齐是顶端，不是基线。
    自绘一次画完，宽高都由我控制，缩窗口也不会歪。

    🚨 设计上刻意做的事
    ---------------
    · 总分用**大字号**：一眼就是它，不是一堆小字里找一个数
    · 星级画成真星星（★），不是文字：「★★★★☆」在任何字体里都能渲染，
      但用 QPainter 画能控制大小和间距，跟分数对齐
    · 三项分条**标注哪一项缺数据**：空白条 + 「无数据」比省略更诚实，
      省略会让人以为「没这一项」，其实是「有这项但这次没测到」
    """

    ROW_H = 26
    HEAD_H = 74

    def __init__(self):
        super().__init__()
        self.grade: dict = {}
        # 🚨 屏蔽状态（2026-12-24）
        # -------------------------
        # 判成污染/死体积峰时，这个分数本身没有意义 —— 它是在
        # 「假设这是样品成分」的前提下算出来的。继续把 36 分大喇喇地
        # 摆在最上面，用户会以为这是"可信度 36%"，然后困惑于
        # 下面为什么写着「可能是背景污染」。
        #
        # 所以给一个屏蔽态：不显示分数，只显示一句为什么不算。
        # 不是把分数藏起来骗人，是**这个分数在这个语境下没有定义**。
        self.blocked: str = ""
        self.setSizePolicy(QSizePolicy.Expanding, QSizePolicy.Fixed)
        self.setFixedHeight(self.HEAD_H + self.ROW_H * 3 + 10)

    def set_grade(self, grade: dict | None):
        self.grade = grade or {}
        self.update()

    def set_blocked(self, reason: str = ""):
        """屏蔽评分显示。

        reason 为空表示恢复显示；非空则只画这段话，不画分数。
        文字里要讲清「为什么这里没有分数」，不是简单地说"无数据"。

        ⚠️ 屏蔽时把高度收起来（2026-12-24 看截图调）
        -----------------------------------------
        固定高度是给「大分数 + 三条分条」留的。屏蔽态只有几行字，
        不收缩的话下面会空出一大片，看着像加载失败。
        用 sizeHint 让布局自己算 —— 但 QWidget 的默认 sizeHint 不可靠，
        所以显式 setFixedHeight。
        """
        self.blocked = reason or ""
        if self.blocked:
            # 按字数估行数：卡片宽约 300px，中文字号 9pt ≈ 每行 24 字
            n_lines = sum(max(1, len(seg) // 22 + 1)
                          for seg in self.blocked.split("\n"))
            self.setFixedHeight(max(96, 16 + n_lines * 20))
        else:
            self.setFixedHeight(self.HEAD_H + self.ROW_H * 3 + 10)
        self.update()

    # 三行的定义：（键, 标签, 说明）
    ROWS = [
        ("mz_score", "m/z 吻合", "按绝对偏差分档"),
        ("iso_score", "同位素吻合", "M+1 / M+2 实测 vs 理论"),
        ("ms2_score", "二级谱吻合", "碎片解释率超出随机的量"),
    ]

    @staticmethod
    def _bar_color(score: float) -> str:
        if score >= 80:
            return C_HIGH
        if score >= 50:
            return C_MED
        return C_LOW

    def paintEvent(self, ev):
        p = QPainter(self)
        p.setRenderHint(QPainter.Antialiasing)
        # 🚨 必须先擦底（2026-12-23 真实截图抓到的 bug）
        # -------------------------------------------------
        # QWidget 自绘时**不会自动清空背景**。第一版漏了这句，
        # 连续分析两个峰时新旧文字全叠在一起 —— 截图里
        # 「同位素吻合」标签和上一次的「49」压在同一位置，糊成一团。
        # IsotopeBar 有这个 fillRect，这里照做。
        p.fillRect(self.rect(), QColor(CARD))

        g = self.grade
        # 屏蔽态优先：污染/死体积峰不给分
        if self.blocked:
            p.setPen(QColor(MUTED))
            p.setFont(QFont(FONT_UI, 9))
            p.drawText(self.rect().adjusted(4, 0, -4, 0),
                       Qt.AlignLeft | Qt.AlignTop | Qt.TextWordWrap,
                       self.blocked)
            return

        if not g.get("available"):
            p.setPen(QColor(MUTED))
            p.setFont(QFont(FONT_UI, 9))
            p.drawText(self.rect(), Qt.AlignCenter, "还没有评分")
            return

        total = g.get("total", 0)
        stars = g.get("stars", 0)
        color = QColor(self._bar_color(total))

        # ---- 左侧：大分数 + /100 ----
        # 分数和「/100」必须贴在一起读成「83 分」，中间不能插东西。
        x = 2
        color = QColor(self._bar_color(total))
        p.setPen(color)
        f = QFont(FONT_UI, 30)
        f.setBold(True)
        p.setFont(f)
        num = str(total)
        p.drawText(QRect(x, 0, 90, 46), Qt.AlignLeft | Qt.AlignVCenter, num)
        w_num = QFontMetrics(f).horizontalAdvance(num)

        p.setPen(QColor(MUTED))
        p.setFont(QFont(FONT_UI, 9))
        p.drawText(QRect(x + w_num + 3, 16, 44, 26),
                   Qt.AlignLeft | Qt.AlignVCenter, "/100")

        # ---- 第二行：星级 + 一句话结论 ----
        # 星星和判定语放同一行，读起来是「★★★★☆ 这个结果可以采信」。
        # 第一版把星星放在分数右边、判定语又扔到最右，中间空出一大片，
        # 三者没构成一句话。改成竖着两行：分数 / 星星 + 结论。
        sx = 4
        sy = 56
        for i in range(5):
            self._draw_star(p, sx + 7 + i * 20, sy, 8.5,
                            QColor("#f59e0b") if i < stars else QColor("#e2e8f0"))

        p.setPen(color)
        f2 = QFont(FONT_UI, 10)
        f2.setBold(True)
        p.setFont(f2)
        verdict = ("这个结果可以采信" if total >= 85 else
                   "比较可信，建议核一遍关键证据" if total >= 70 else
                   "中等，只能当参考" if total >= 50 else
                   "证据不足，别直接采信" if total >= 30 else
                   "基本可以否定，不要用")
        p.drawText(QRect(sx + 5 * 20 + 6, sy - 11,
                         max(60, self.width() - sx - 112), 22),
                   Qt.AlignLeft | Qt.AlignVCenter, verdict)

        # ---- 分条 ----
        y = self.HEAD_H
        lab_w = 84
        bar_x = lab_w + 6
        bar_w = max(60, self.width() - bar_x - 96)
        for key, label, tip in self.ROWS:
            v = g.get(key)
            p.setPen(QColor(TEXT))
            p.setFont(QFont(FONT_UI, 8.5))
            p.drawText(QRect(0, y, lab_w, self.ROW_H),
                       Qt.AlignLeft | Qt.AlignVCenter, label)

            if v is None:
                # 缺数据：**连轨道都不画**（2026-12-23 截图发现两次）
                # ------------------------------------------------
                # 第一版：画轨道 + 在轨道上写「无数据」+ 右边还留着数字位。
                #         → 上一次的分数残影留在右边（灰 75）
                # 第二版：去掉数字位，但轨道还画着，右边又补一句说明。
                #         → 「无数据」和「碎片解释率…」两个字串压在同一个
                #           轨道上，糊成一片（截图放大后很清楚）。
                # 现在：不画轨道，只用一行灰字说「无数据（原因）」。
                # **没有条 = 没有这个证据**，视觉上比半条更准确。
                p.setPen(QColor("#94a3b8"))
                p.setFont(QFont(FONT_UI, 8))
                p.drawText(QRect(bar_x, y, bar_w + 52, self.ROW_H),
                           Qt.AlignLeft | Qt.AlignVCenter,
                           f"无数据　·　{tip}")
            else:
                # 轨道
                track = QRectF(bar_x, y + 8, bar_w, 10)
                p.setPen(Qt.NoPen)
                p.setBrush(QBrush(QColor("#eef2f7")))
                p.drawRoundedRect(track, 5, 5)

                fill_w = max(3.0, bar_w * min(100.0, max(0.0, v)) / 100.0)
                p.setBrush(QBrush(QColor(self._bar_color(v))))
                p.drawRoundedRect(QRectF(bar_x, y + 8, fill_w, 10), 5, 5)

                p.setPen(QColor(self._bar_color(v)))
                f3 = QFont(FONT_MONO, 9)
                f3.setBold(True)
                p.setFont(f3)
                p.drawText(QRect(bar_x + bar_w + 6, y, 44, self.ROW_H),
                           Qt.AlignRight | Qt.AlignVCenter, str(v))

            y += self.ROW_H

    @staticmethod
    def _draw_star(p: QPainter, cx: float, cy: float, r: float, color: QColor):
        """画一个五角星。用极坐标算 10 个顶点（外 5 + 内 5 交替）。"""
        import math
        path = []
        for i in range(10):
            rad = r if i % 2 == 0 else r * 0.42
            ang = -math.pi / 2 + i * math.pi / 5
            path.append((cx + rad * math.cos(ang), cy + rad * math.sin(ang)))
        from PySide6.QtGui import QPolygonF
        from PySide6.QtCore import QPointF
        poly = QPolygonF([QPointF(a, b) for a, b in path])
        p.setPen(Qt.NoPen)
        p.setBrush(QBrush(color))
        p.drawPolygon(poly)


class IsotopeBar(QWidget):
    """实测 vs 理论 同位素强度对比。

    为什么自己画不用 matplotlib：
    引进 matplotlib 要几十 MB 和几秒启动时间，就为了几根柱子 —— 不值。
    而且这个图要嵌在信息流里，越轻越好。

    ⚠️ 两个设计决定（2026-12-22 截图验证后改）
    ----------------------------------------
    1. **纵轴不从 0 到最大值均分，而是用对数或压缩尺度？不用 —— 改成
       把 M 排除在「最大值」之外单独标。**
       原来 M=100% 占满高度，M+1=11% 只能画 1/9 高，肉眼看像没有。
       但同位素比值的意义恰恰在 M+1/M+2 上，M 本身没有信息量
       （它恒等于 100%）。所以：**M 柱固定画到顶部并标 100%，纵轴刻度
       按 M+1 及之后的最大值算**，这样 M+1/M+2 的差异才看得清。

    2. **图例移到右侧竖排，不跟数值标签抢同一条底线。**
    """

    def __init__(self):
        super().__init__()
        self.observed: dict[str, float] = {}
        self.theory: dict[str, float] = {}
        self.setMinimumHeight(170)
        self.setSizePolicy(QSizePolicy.Expanding, QSizePolicy.Fixed)
        self._labels: list[str] = []

    def set_data(self, observed, theory):
        self.observed = observed or {}
        self.theory = theory or {}
        keys = []
        for k in ("M", "M+1", "M+2", "M+3", "M+4"):
            if self.observed.get(k) is not None or self.theory.get(k) is not None:
                keys.append(k)
        self._labels = keys
        self.update()

    def paintEvent(self, ev):
        p = QPainter(self)
        p.setRenderHint(QPainter.Antialiasing)
        p.fillRect(self.rect(), QColor(CARD))

        if not self._labels:
            p.setPen(QColor(MUTED))
            p.setFont(QFont(FONT_UI, 9))
            p.drawText(self.rect(), Qt.AlignCenter, "没有同位素数据")
            return

        pad_l, pad_r, pad_t, pad_b = 46, 96, 22, 38
        w = self.width() - pad_l - pad_r
        h = self.height() - pad_t - pad_b
        n = len(self._labels)
        slot = w / n
        bar_w = min(40, slot * 0.36)

        # 纵轴量程：M 柱固定满高（它恒为 100%，没有信息量），
        # 其余按 M+1 及之后的最大值定，让差异看得清。
        others = [self.observed.get(k, 0) or 0 for k in self._labels[1:]]
        others += [self.theory.get(k, 0) or 0 for k in self._labels[1:]]
        vmax = max(max(others) if others else 1.0, 1.0) * 1.25

        # 网格 + 刻度（刻度只标非 M 部分的量程）
        p.setFont(QFont(FONT_MONO, 7))
        for i in range(5):
            y = pad_t + h * i / 4
            p.setPen(QPen(QColor("#eef2f7"), 1))
            p.drawLine(int(pad_l), int(y), int(pad_l + w), int(y))
            val = vmax * (4 - i) / 4
            p.setPen(QColor(MUTED))
            p.drawText(0, int(y) - 7, pad_l - 6, 14,
                       Qt.AlignRight | Qt.AlignVCenter, f"{val:.0f}")

        for i, k in enumerate(self._labels):
            cx = pad_l + slot * (i + 0.5)
            obs = self.observed.get(k)
            theo = self.theory.get(k)

            def bar_h(v):
                if v is None or v <= 0:
                    return 0.0
                if k == "M":
                    return h          # M 固定满高
                return h * min(v, vmax) / vmax

            # 理论：空心柱（在后面，稍宽）
            if theo is not None and theo > 0:
                bh = bar_h(theo)
                x = cx - bar_w - 1
                p.setPen(QPen(QColor("#94a3b8"), 1.4))
                p.setBrush(Qt.NoBrush)
                p.drawRect(int(x), int(pad_t + h - bh), int(bar_w), int(bh))

            # 实测：实心柱（在前面）
            if obs is not None and obs > 0:
                bh = bar_h(obs)
                x = cx + 1
                p.setPen(Qt.NoPen)
                p.setBrush(QBrush(QColor(PRIMARY if k == "M" else "#60a5fa")))
                p.drawRect(int(x), int(pad_t + h - bh), int(bar_w), int(bh))

            # 横轴标签
            p.setPen(QColor(TEXT))
            p.setFont(QFont(FONT_UI, 8, QFont.Bold))
            p.drawText(int(cx - slot / 2), int(pad_t + h + 4),
                       int(slot), 14, Qt.AlignCenter, k)

            # 数值（实测 / 理论）
            p.setFont(QFont(FONT_MONO, 7))
            if obs is not None:
                p.setPen(QColor(PRIMARY))
                txt = f"{obs:.1f}"
            else:
                txt = "—"
                p.setPen(QColor(MUTED))
            p.drawText(int(cx - slot / 2), int(pad_t + h + 18),
                       int(slot), 14, Qt.AlignCenter, txt)

        # 图例：竖排放右侧，不跟数值抢底线
        lx = self.width() - pad_r + 10
        ly = pad_t + 6
        p.setFont(QFont(FONT_UI, 7))
        p.setPen(Qt.NoPen)
        p.setBrush(QBrush(QColor(PRIMARY)))
        p.drawRect(lx, ly, 9, 8)
        p.setPen(QColor(MUTED))
        p.drawText(lx + 13, ly + 8, "实测")
        ly += 18
        p.setPen(QPen(QColor("#94a3b8"), 1.2))
        p.setBrush(Qt.NoBrush)
        p.drawRect(lx, ly, 9, 8)
        p.setPen(QColor(MUTED))
        p.drawText(lx + 13, ly + 8, "理论")
        ly += 18
        p.setPen(QColor("#94a3b8"))
        p.drawText(lx, ly + 8, "M 固定满高")
        p.drawText(lx, ly + 20, "（恒 100%）")


# ── 小工具 ────────────────────────────────────────────────────────
def card(widget=None) -> QFrame:
    """套一层白底圆角卡片。"""
    f = QFrame()
    f.setObjectName("card")
    lay = QVBoxLayout(f)
    lay.setContentsMargins(16, 14, 16, 14)
    lay.setSpacing(8)
    if widget is not None:
        lay.addWidget(widget)
    return f


def hline():
    ln = QFrame()
    ln.setFrameShape(QFrame.HLine)
    ln.setStyleSheet(f"color:{BORDER}; background:{BORDER}; max-height:1px;")
    return ln


def fmt_pct(v, digits=1):
    return "—" if v is None else f"{v:.{digits}f}%"


# ── .raw 转换：确认对话框 ─────────────────────────────────────────
CONVERT_EXT = (".raw", ".wiff")


def _fmt_size(n: int) -> str:
    if n >= 1e9:
        return f"{n / 1e9:.2f} GB"
    if n >= 1e6:
        return f"{n / 1e6:.0f} MB"
    return f"{n / 1e3:.0f} KB"


def _est_seconds(nbytes: int) -> float:
    """按文件大小估转换耗时。

    实测 69 MB 的 Blk_01_POS.raw 转 7.5 秒，约 0.11 秒/MB。
    这里取 0.13 留点余量 —— 估短了让人以为卡住，估长了只是等得比预期快，
    后者体验更好。
    """
    return max(3.0, nbytes / 1e6 * 0.13)


def _short_path(p: str, maxlen: int = 62) -> str:
    """把长路径压成「C:\\…\\末两节」的形式。

    为什么不直接全显示：缓存目录长这样 ——
        C:\\Users\\tyliu\\AppData\\Local\\Temp\\MolPredict_convert\\Blk_01_POS_1586ffd6b8cda1c4\\Blk_01_POS.mzML
    90 多个字符，塞在 620px 宽的对话框里必然换行，而且断在一个毫无意义
    的位置（实测断成了「结果在这里：\\nC:\\n\\Users\\...」，单独一行一个
    「C:」）。压掉中间那串对用户没信息量的用户名/AppData/Temp，
    留下盘符和最末两节，一眼就知道在哪。
    """
    if len(p) <= maxlen:
        return p
    drive, rest = os.path.splitdrive(p)
    parts = [x for x in rest.split(os.sep) if x]
    if len(parts) <= 2:
        return p
    tail = os.sep.join(parts[-2:])
    return f"{drive}{os.sep}…{os.sep}{tail}"


class RawConvertDialog(QDialog):
    """选了 .raw / .wiff 时先弹这个，让用户确认 msconvert 和输出位置。

    🚨 为什么要弹（泰哥 2026-12-24 提）
    ---------------------------------
    .raw 不是直接读的，要先调外部程序 msconvert 转成 mzML。这一步会：
      ① 依赖一个可能没装、或装了好几个版本的第三方程序
      ② 在磁盘上生成一个和原文件差不多大的文件（几十到几百 MB）

    这两件事都该让用户知道并且能改，而不是背着人偷偷做。
    出了问题（找不到 msconvert、C 盘满了）至少知道该去哪儿改哪儿。

    🚨 窗口的「状态」必须跟着输出位置实时变，不能固定（2026-12-24 泰哥指出）
    ---------------------------------------------------------------------
    第一版把「这个文件已经转换过了」做成了整个窗口的固定状态：一进来就把
    标题改成「已经转换好了」、按钮改成「使用这份结果」、占用那栏写「无需
    占用新空间」。然后用户在输出位置里填了一个新目录，界面**毫无反应** ——
    按钮还是「使用这份结果」，点了就真去用旧缓存，输出位置那个输入框等于
    装饰。泰哥就是踩这个：他想重新转到 testdata 下，发现「不让选」。

    根因是把「有缓存」当成了文件的属性，其实它是「**这个输出目录里**有没有
    成品」的属性。换目录就是要转。所以现在四个状态全部由 _refresh_state()
    按当前输入框内容现算，任何一处改动都会重新判断。
    """

    def __init__(self, src: str, parent=None):
        super().__init__(parent)
        self.setWindowTitle("转换 .raw 前确认")
        self.setMinimumWidth(620)
        self.setModal(True)

        self.src = src
        self.ok_clicked = False
        self.result_msconvert = ""
        self.result_out_dir = ""
        self.remember = False
        # 这个文件已有的转换结果（可能不在当前输出位置下），空串表示没有
        self._cached_elsewhere = ""
        # 点「使用上次的结果」时置真 —— 让调用方知道别按输出位置去算路径
        self.use_cached = False

        try:
            self.size = os.path.getsize(src)
        except OSError:
            self.size = 0

        v = QVBoxLayout(self)
        v.setContentsMargins(20, 18, 20, 16)
        v.setSpacing(12)

        self.head = QLabel("这个文件要先转换成 mzML 才能读")
        self.head.setObjectName("dlgTitle")
        v.addWidget(self.head)

        self.sub = QLabel(
            "ProteoWizard 的 msconvert 负责转换。转换结果会缓存起来，"
            "同一个文件再选一次就不用重转了。"
        )
        self.sub.setObjectName("dlgHint")
        self.sub.setWordWrap(True)
        v.addWidget(self.sub)

        # ── 源文件 ──
        grid = QGridLayout()
        grid.setHorizontalSpacing(10)
        grid.setVerticalSpacing(9)
        grid.setColumnStretch(1, 1)
        r = 0
        grid.addWidget(self._lbl("源文件"), r, 0)
        src_lbl = QLabel(os.path.basename(src))
        src_lbl.setObjectName("dlgValue")
        src_lbl.setToolTip(src)
        self.est_lbl = QLabel(
            f"{_fmt_size(self.size)}　·　预计 {_est_seconds(self.size):.0f} 秒"
        )
        self.est_lbl.setObjectName("dlgHint")
        row0 = QWidget()
        h0 = QHBoxLayout(row0)
        h0.setContentsMargins(0, 0, 0, 0)
        h0.setSpacing(10)
        h0.addWidget(src_lbl)
        h0.addWidget(self.est_lbl)
        h0.addStretch(1)
        grid.addWidget(row0, r, 1)
        r += 1

        # ── msconvert 路径 ──
        grid.addWidget(self._lbl("msconvert"), r, 0)
        self.msc_edit = QLineEdit()
        self.msc_edit.setObjectName("dlgEdit")
        self.msc_edit.setPlaceholderText("msconvert.exe 的完整路径")
        self.msc_row = QWidget()
        hm = QHBoxLayout(self.msc_row)
        hm.setContentsMargins(0, 0, 0, 0)
        hm.setSpacing(6)
        hm.addWidget(self.msc_edit, 1)
        b1 = QPushButton("浏览…")
        b1.setObjectName("ghostBtn")
        b1.setFixedWidth(70)
        b1.clicked.connect(self._pick_msconvert)
        hm.addWidget(b1)
        grid.addWidget(self.msc_row, r, 1)
        r += 1

        # ── 输出目录 ──
        grid.addWidget(self._lbl("输出位置"), r, 0)
        self.out_edit = QLineEdit()
        self.out_edit.setObjectName("dlgEdit")
        self.out_row = QWidget()
        ho = QHBoxLayout(self.out_row)
        ho.setContentsMargins(0, 0, 0, 0)
        ho.setSpacing(6)
        ho.addWidget(self.out_edit, 1)
        b2 = QPushButton("浏览…")
        b2.setObjectName("ghostBtn")
        b2.setFixedWidth(70)
        b2.clicked.connect(self._pick_out)
        ho.addWidget(b2)
        grid.addWidget(self.out_row, r, 1)
        r += 1

        # ── 磁盘占用 ──
        grid.addWidget(self._lbl("将占用"), r, 0)
        self.disk_lbl = QLabel()
        self.disk_lbl.setObjectName("dlgHint")
        self.disk_lbl.setWordWrap(True)
        grid.addWidget(self.disk_lbl, r, 1)
        v.addLayout(grid)
        self.disk_row = r

        # ── 状态提示条（绿=已就绪 / 蓝=别处有旧结果）──
        self.cached_lbl = QLabel()
        self.cached_lbl.setObjectName("dlgCached")
        self.cached_lbl.setWordWrap(True)
        self.cached_lbl.hide()
        v.addWidget(self.cached_lbl)

        # ── 缺失 msconvert 时的引导 ──
        self.warn = QLabel()
        self.warn.setObjectName("dlgWarn")
        self.warn.setWordWrap(True)
        self.warn.hide()
        v.addWidget(self.warn)

        self.remember_cb = QCheckBox("记住这些设置，以后不再询问")
        self.remember_cb.setObjectName("dlgCheck")
        v.addWidget(self.remember_cb)

        v.addSpacing(2)
        btns = QHBoxLayout()
        btns.addStretch(1)
        cancel = QPushButton("取消")
        cancel.setObjectName("ghostBtn")
        cancel.setFixedWidth(90)
        cancel.clicked.connect(self.reject)
        btns.addWidget(cancel)
        # 「用上次的结果」只在「别处有旧结果、当前输出位置却是空的」时出现。
        # 没有这一条，用户想用旧结果就必须把输出位置手动填回去 —— 等于让他
        # 记路径，而这正是这个软件不该干的事。
        self.use_btn = QPushButton("用上次的结果")
        self.use_btn.setObjectName("ghostBtn")
        self.use_btn.clicked.connect(self._on_use_cached)
        self.use_btn.hide()
        btns.addWidget(self.use_btn)
        self.go = QPushButton("开始转换")
        self.go.setObjectName("goBtn")
        self.go.setDefault(True)
        self.go.clicked.connect(self._on_go)
        btns.addWidget(self.go)
        v.addLayout(btns)

        self._prefill()
        # ⚠️ 必须在 _prefill 之后接，否则 setText 触发的那次刷新会
        #    在控件还没建完时就开始算状态
        self.out_edit.textChanged.connect(self._on_out_changed)
        self.msc_edit.textChanged.connect(self._on_msc_changed)
        self._refresh_state()

    # ---- 内部 ----
    @staticmethod
    def _lbl(t):
        lb = QLabel(t)
        lb.setObjectName("dlgKey")
        lb.setAlignment(Qt.AlignRight | Qt.AlignVCenter)
        return lb

    def _prefill(self):
        import spectra
        cfg = QSettings("MolPredict", "MolPredict")
        msc = cfg.value("convert/msconvert", "", type=str) or spectra.find_msconvert()
        # ⚠️ 默认输出目录必须**按文件分**（2026-12-24）
        # 一开始想用 spectra.convert_root() 当默认值，但那是个共用根目录：
        # 两份同名 .raw（POS/NEG 各一份是常态）转出来的 .mzML 会撞名，
        # 后一份覆盖前一份，缓存判定还会张冠李戴。
        # 用户在弹窗里也可以改成任意目录 —— 那就由他自己负责不撞名。
        out = cfg.value("convert/outdir", "", type=str) or spectra.default_convert_dir(self.src)
        self.msc_edit.setText(msc)
        self.out_edit.setText(out)
        # ⚠️ 长路径默认只显示结尾（光标在末尾），用户看不到盘符（2026-12-24 截图发现）
        #    输出目录是这种长路径时，QLineEdit 只露出「...\Local\Temp\MolPredict_...」，
        #    连 C 盘还是 E 盘都看不出来 —— 而这正是用户要确认的关键信息。
        #    把光标移到开头，就永远先露盘符。
        self.out_edit.setCursorPosition(0)
        self.msc_edit.setCursorPosition(0)

    # ---- 状态判定 ----
    def _target_path(self) -> str:
        """当前输出位置下，这个文件转换后应该叫什么。"""
        out = self.out_edit.text().strip()
        if not out:
            return ""
        return os.path.join(
            out, os.path.splitext(os.path.basename(self.src))[0] + ".mzML"
        )

    @staticmethod
    def _exists(p: str) -> bool:
        return bool(p) and os.path.exists(p) and os.path.getsize(p) > 0

    def _on_out_changed(self):
        self.out_edit.setCursorPosition(0) if not self.out_edit.hasFocus() else None
        self._refresh_state()

    def _on_msc_changed(self):
        if not self.msc_edit.hasFocus():
            self.msc_edit.setCursorPosition(0)
        self._refresh_state()

    def _refresh_state(self):
        """按当前输入框内容重新决定窗口长什么样。

        四个状态，全部现算 —— 任何一处输入变了都会回到这里重新判断，
        不会出现「按钮含义和输入框内容对不上」的情况。
        """
        import spectra

        target = self._target_path()
        ready = self._exists(target)          # 当前输出位置里已有成品
        # 别处是否有旧结果（默认缓存目录下）
        else_cache = spectra.cached_readable(self.src)
        if else_cache and target and os.path.normcase(else_cache) == os.path.normcase(target):
            else_cache = ""                    # 就是当前这个，不算「别处」
        self._cached_elsewhere = else_cache or ""

        msc = self.msc_edit.text().strip()
        msc_ok = bool(msc) and os.path.exists(msc)

        # ① 没装 msconvert
        if not msc_ok:
            self._show_missing()
            self.use_btn.setVisible(bool(self._cached_elsewhere))
            self.cached_lbl.setVisible(bool(self._cached_elsewhere))
            if self._cached_elsewhere:
                self._render_cached_banner(self._cached_elsewhere, ready=False)
            self._refresh_disk_hint()
            return

        self.warn.hide()

        # ② 当前输出位置里已经有成品
        if ready:
            self.head.setText("这个文件已经转换好了")
            self.sub.setText("上面这个输出位置里已经有转换结果，直接读取就行。")
            self.est_lbl.setText(_fmt_size(self.size) + "　·　已转换过")
            self._render_cached_banner(target, ready=True)
            self.cached_lbl.show()
            self.use_btn.hide()
            self.go.setText("使用这份结果")
            self.remember_cb.setText("以后遇到已转换的文件就不再询问")
            self._refresh_disk_hint()
            return

        # ③ 别处有旧结果，但当前输出位置是空的 —— 要转，但给一条捷径
        self.head.setText("这个文件要先转换成 mzML 才能读")
        self.est_lbl.setText(
            f"{_fmt_size(self.size)}　·　预计 {_est_seconds(self.size):.0f} 秒"
        )
        if self._cached_elsewhere:
            self.sub.setText(
                "上次在别的位置转换过这个文件。想换到上面这个位置，就点「开始转换」；"
                "想直接用旧的，点「用上次的结果」。"
            )
            self._render_cached_banner(self._cached_elsewhere, ready=False)
            self.cached_lbl.show()
            self.use_btn.show()
        else:
            self.sub.setText(
                "ProteoWizard 的 msconvert 负责转换。转换结果会缓存起来，"
                "同一个文件再选一次就不用重转了。"
            )
            self.cached_lbl.hide()
            self.use_btn.hide()
        self.go.setText("开始转换")
        self.remember_cb.setText("记住这些设置，以后不再询问")
        self._refresh_disk_hint()

    def _render_cached_banner(self, path: str, ready: bool):
        """绿色（已就绪）只用于「当前输出位置里就有」；
        蓝色表示「旧结果在别处，用不用由你决定」。"""
        if ready:
            self.cached_lbl.setObjectName("dlgCached")
            self.cached_lbl.setText(
                f"输出位置里已有结果：{_short_path(path)}"
                f"（{_fmt_size(os.path.getsize(path))}）\n"
                f"不用再转，直接读取即可。"
            )
        else:
            self.cached_lbl.setObjectName("dlgInfo")
            self.cached_lbl.setText(
                f"上次转换的结果在别处：{_short_path(path)}"
                f"（{_fmt_size(os.path.getsize(path))}）"
            )
        self.cached_lbl.setToolTip(path)
        # 换 objectName 之后必须重新 polish，否则 QSS 不会重新应用，
        # 蓝色提示条会顶着上一轮的绿底出来（Qt 的样式缓存行为）
        self.cached_lbl.style().unpolish(self.cached_lbl)
        self.cached_lbl.style().polish(self.cached_lbl)
        self.cached_lbl.update()

    def mark_cached(self, cached_path: str):
        """外部（主窗口）告知：这个文件已经转过，结果在 cached_path。

        ⚠️ 这里**不直接改界面**，只把它塞进状态机（2026-12-24）
        ------------------------------------------------------------------
        第一版在这里把标题、按钮、占用全改死了，结果用户一改输出路径界面
        不跟着变（泰哥反馈的 bug）。现在它只负责先把输出位置预填到那个
        有缓存的目录，剩下的交给 _refresh_state() —— 用户随后怎么改，
        界面就跟到哪儿。
        """
        if not cached_path:
            return
        d = os.path.dirname(cached_path)
        if d and os.path.isdir(d):
            self.out_edit.setText(d)
            self.out_edit.setCursorPosition(0)
        self._refresh_state()

    def _show_missing(self):
        """找不到 msconvert 时的提示。

        不给「确定」按钮直接失败 —— 用户可能装在别的盘，或者用的是
        ProteoWizard 的便携版。让他手动指一下比让他自己去猜装哪了有用。
        """
        self.warn.setText(
            "没找到 msconvert.exe。要读 .raw 必须先装 ProteoWizard"
            "（proteowizard.sourceforge.io，免费），装完通常会自动找到；"
            "如果装在别的位置，点上面的「浏览…」指定 msconvert.exe。"
            "也可以先选 .mzXML / .mzML 文件 —— 这两种不用转换。"
        )
        self.warn.show()
        self.go.setText("检查后继续")

    def _pick_msconvert(self):
        cur = self.msc_edit.text().strip()
        start = os.path.dirname(cur) if cur and os.path.isdir(os.path.dirname(cur)) else ""
        p, _ = QFileDialog.getOpenFileName(
            self, "选择 msconvert.exe", start, "msconvert (msconvert.exe);;所有文件 (*)"
        )
        if p:
            self.msc_edit.setText(p)
            self.msc_edit.setCursorPosition(0)
            # setText 已经触发了 _on_msc_changed → _refresh_state，
            # 界面状态会自己跟上，这里不用再手动改按钮文字

    def _pick_out(self):
        cur = self.out_edit.text().strip()
        d = QFileDialog.getExistingDirectory(
            self, "选择转换结果的存放位置", cur if os.path.isdir(cur) else ""
        )
        if d:
            self.out_edit.setText(d)
            self.out_edit.setCursorPosition(0)
            # 同上：textChanged 会触发刷新

    def _on_use_cached(self):
        """用别处的旧结果 —— 把输出位置填回去、直接确认。"""
        p = self._cached_elsewhere
        if not p or not os.path.exists(p):
            self._refresh_state()
            return
        self.use_cached = True
        self.result_msconvert = self.msc_edit.text().strip()
        self.result_out_dir = os.path.dirname(p)
        self.remember = self.remember_cb.isChecked()
        self.ok_clicked = True
        self._save_cfg()
        self.accept()

    def _refresh_disk_hint(self):
        # 输出大小和源文件差不多（mzML 是文本+xml 头，比二进制 raw 略小或略大）
        est = self.size
        d = self.out_edit.text().strip()
        free = ""
        color = ""
        try:
            import shutil as _sh
            if d and os.path.isdir(d):
                u = _sh.disk_usage(d)
                free = f"，该盘剩余 {_fmt_size(u.free)}"
                if u.free < est * 1.2:
                    color = C_LOW
        except Exception:
            pass
        self.disk_lbl.setStyleSheet(f"color:{color};" if color else "")
        self.disk_lbl.setText(f"约 {_fmt_size(est)}（和源文件差不多大）{free}")

    def _save_cfg(self):
        cfg = QSettings("MolPredict", "MolPredict")
        cfg.setValue("convert/msconvert", self.result_msconvert)
        cfg.setValue("convert/outdir", self.result_out_dir)
        cfg.setValue("convert/skip_confirm", self.remember)
        cfg.sync()

    def _on_go(self):
        msc = self.msc_edit.text().strip()
        out = self.out_edit.text().strip()
        if not msc or not os.path.exists(msc):
            self._show_missing()
            return
        if not out:
            out = os.path.dirname(msc)
            self.out_edit.setText(out)
        try:
            os.makedirs(out, exist_ok=True)
        except OSError as e:
            self.warn.setText(f"输出位置无法创建：{e}")
            self.warn.show()
            return

        # ⚠️ 到这里必须明确回答一个问题：这次到底转不转（2026-12-24）
        # ------------------------------------------------------------
        # 「当前输出位置已有成品」→ 不转，直接用（按钮文字也是这么写的）
        # 其余情况（含：改了输出位置）→ 一定转。这一条是泰哥那个 bug 的
        # 根因：原来按钮不管输入框里填什么都叫「使用这份结果」，
        # 点了就走缓存，用户指定的新目录被完全忽略。
        #
        # 注意这里不能写 self.use_cached = False —— 那个值只由「用上次的结果」
        # 按钮决定。这里保持默认 False，让调用方按 result_out_dir 去转换。
        target = self._target_path()
        self.use_cached = self._exists(target)

        self.result_msconvert = msc
        self.result_out_dir = out
        self.remember = self.remember_cb.isChecked()
        self.ok_clicked = True
        self._save_cfg()
        self.accept()


class ConvertProgressDialog(QDialog):
    """转换进度窗口。

    为什么自己写一个而不用 QProgressDialog：
      QProgressDialog 的取消按钮是「关闭即取消」，没有失败后的错误展示位，
      而且不确定态（进度算不出来）时它会把进度条藏起来，界面反而像死了。
      这个窗口要同时承担「转换中」「成功」「失败」三种状态。

    ⚠️ 进度条范围用 0~1000 而不是 0~100：msconvert 一次刷 900 张谱，
       按整数百分比走会有一半的 tick 落在同一个像素上，看着像卡顿。
    """

    def __init__(self, src: str, parent=None):
        super().__init__(parent)
        self.setWindowTitle("正在转换格式")
        self.setMinimumWidth(520)
        self.setModal(True)
        # 转换中不允许用 Esc/关闭按钮溜走 —— 那样进程还在后台转，
        # 用户以为取消了，磁盘却在涨。必须走「取消」按钮才会真的杀进程。
        self.setWindowFlags(self.windowFlags() & ~Qt.WindowCloseButtonHint)

        self.done_ok = False
        self.failed_msg = ""
        self._failed = False
        self._t0 = None
        self._elapsed = 0

        v = QVBoxLayout(self)
        v.setContentsMargins(20, 18, 20, 16)
        v.setSpacing(10)

        self.title = QLabel("正在把 .raw 转成 mzML")
        self.title.setObjectName("dlgTitle")
        v.addWidget(self.title)

        self.sub = QLabel(os.path.basename(src))
        self.sub.setObjectName("dlgHint")
        v.addWidget(self.sub)

        self.bar = QProgressBar()
        self.bar.setObjectName("dlgBar")
        self.bar.setRange(0, 1000)
        self.bar.setValue(0)
        self.bar.setTextVisible(False)
        self.bar.setFixedHeight(10)
        v.addWidget(self.bar)

        row = QHBoxLayout()
        self.stage = QLabel("准备中…")
        self.stage.setObjectName("dlgHint")
        row.addWidget(self.stage, 1)
        self.clock = QLabel("")
        self.clock.setObjectName("dlgHint")
        row.addWidget(self.clock)
        v.addLayout(row)

        self.detail = QLabel("")
        self.detail.setObjectName("dlgErr")
        self.detail.setWordWrap(True)
        self.detail.hide()
        v.addWidget(self.detail)

        btns = QHBoxLayout()
        btns.addStretch(1)
        self.btn = QPushButton("取消")
        self.btn.setObjectName("ghostBtn")
        self.btn.setFixedWidth(90)
        self.btn.clicked.connect(self._on_cancel)
        btns.addWidget(self.btn)
        v.addLayout(btns)

        self.worker: ConvertWorker | None = None
        self.timer = QTimer(self)
        self.timer.setInterval(200)
        self.timer.timeout.connect(self._tick_clock)

    def start(self, worker: ConvertWorker):
        self.worker = worker
        worker.tick.connect(self.on_tick)
        worker.ok.connect(self.on_ok)
        worker.fail.connect(self.on_fail)
        self._t0 = time.monotonic()
        self.timer.start()
        worker.start()
        self.exec()

    def _tick_clock(self):
        if self._t0 is None:
            return
        self._elapsed = time.monotonic() - self._t0
        self.clock.setText(f"已用 {self._elapsed:.0f} 秒")

    def on_tick(self, frac: float, text: str):
        if frac < 0:
            # 不确定态：改成忙碌条，别让 0% 停在那里像卡住
            self.bar.setRange(0, 0)
        else:
            if self.bar.maximum() == 0:
                self.bar.setRange(0, 1000)
            self.bar.setValue(int(frac * 1000))
        if text:
            self.stage.setText(text)

    def on_ok(self, out_path: str):
        self.done_ok = True
        self.timer.stop()
        self.bar.setRange(0, 1000)
        self.bar.setValue(1000)
        self.stage.setText("转换完成")
        # 留 400ms 让用户看到 100%，再关 —— 直接关会让人不确定到底成没成
        QTimer.singleShot(400, self.accept)

    def on_fail(self, msg: str):
        self.failed_msg = msg
        self.timer.stop()
        if "已取消" in msg:
            self.reject()
            return
        # 失败态把进度条整个藏掉（2026-12-24 截图发现）
        # 留一条 0% 的空进度条在「转换失败」标题下面很怪 ——
        # 用户会以为还有希望，或者以为程序卡在起点。
        self.bar.hide()
        self.stage.setText("")
        self.clock.setText("")
        self.title.setText("转换失败")
        self.detail.setText(msg)
        self.detail.show()
        self.btn.setText("关闭")
        # ⚠️ 不能用 self.btn.disconnect()（2026-12-24）
        # 无参 disconnect() 在 PySide6 里会抛 TypeError（需要至少一个参数）。
        # 这里本来是想把「取消」的槽换成「关闭」，其实不必断 ——
        # 用一个标志位决定 _on_cancel 的行为就够了，少一处易错的动态连接。
        self._failed = True
        self.setWindowFlags(self.windowFlags() | Qt.WindowCloseButtonHint)
        self.show()
        self.resize(self.width(), self.sizeHint().height())

    def _on_cancel(self):
        if self._failed:
            self.reject()
            return
        if self.worker is not None and self.worker.isRunning():
            self.btn.setEnabled(False)
            self.btn.setText("正在停止…")
            self.stage.setText("正在中止转换…")
            self.bar.setRange(0, 0)
            self.worker.cancel()      # 只置标志，线程会在读下一字节时杀进程
            return
        self.reject()

    def closeEvent(self, e):
        # 转完了才允许关；转的过程中只能走取消按钮
        if self.done_ok or self.failed_msg or self.worker is None \
                or not self.worker.isRunning():
            super().closeEvent(e)
        else:
            e.ignore()


# ── 主窗口 ────────────────────────────────────────────────────────
class MainWindow(QMainWindow):
    def __init__(self):
        super().__init__()
        self.setWindowTitle("MolPredict · 分子式预测")
        self.resize(1180, 800)

        self.file_path: str = ""
        # 实际交给 solve/spectra 读的路径（2026-12-24）
        # .raw 转换后是 mzML，两者不同。分析时必须用这个，不能用 file_path ——
        # 否则 solve.py 深处的 ensure_readable 会按默认目录重新找产物。
        self.readable_path: str = ""
        # 空白通道（2026-12-25）
        # 🚨 空白不是必选项，也不影响分子式推断 —— 它只给污染诊断
        # 提供一条实测证据。没选的时候，诊断退回纯形状推断。
        self.blank_path: str = ""
        self.blank_readable: str = ""
        self.result: dict | None = None
        self.worker: AnalyzeWorker | None = None
        self.warmer: IndexWarmer | None = None
        self._filling_table = False

        self._build_ui()
        self._apply_style()
        self._set_status("输入 m/z 后按回车；有 .raw/.mzXML 就选上，能多用同位素和二级谱。")

    # ---------------- UI ----------------
    def _build_ui(self):
        root = QWidget()
        self.setCentralWidget(root)
        outer = QVBoxLayout(root)
        outer.setContentsMargins(0, 0, 0, 0)
        outer.setSpacing(0)

        # 顶部控制条
        outer.addWidget(self._build_topbar())

        # 主体：左右分栏
        split = QSplitter(Qt.Horizontal)
        split.setChildrenCollapsible(False)
        split.addWidget(self._build_left_scrolled())
        split.addWidget(self._build_right())
        split.setStretchFactor(0, 0)
        split.setStretchFactor(1, 1)
        split.setSizes([400, 780])
        outer.addWidget(split, 1)

        # 状态栏
        self.status = QLabel()
        self.status.setObjectName("status")
        outer.addWidget(self.status)

    def _build_left_scrolled(self):
        """给左栏套一层 QScrollArea。

        🚨 为什么必须加（2026-12-23 真实截图抓到的 bug）
        --------------------------------------------
        加了评分板（188px）之后，左栏总高度超出了窗口：
        结论卡 ~480 + 依据卡 ~250 + 警告框 ~200 + 按钮 ≈ 950px，
        而窗口才 900 高。**没有滚动区域时 Qt 不会压缩，而是让控件互相重叠** ——
        截图里「依据」卡直接压在了评分板的「同位素吻合」那一行上面，
        文字糊成一团。

        加了之后：内容再多也只会出现滚动条，不会重叠。
        横向不滚动（setHorizontalScrollBarPolicy=AlwaysOff）——
        宽度由 splitter 决定，内容自适应。
        """
        inner = self._build_left()
        sc = QScrollArea()
        sc.setWidget(inner)
        sc.setWidgetResizable(True)
        sc.setFrameShape(QFrame.NoFrame)
        sc.setHorizontalScrollBarPolicy(Qt.ScrollBarAlwaysOff)
        sc.setVerticalScrollBarPolicy(Qt.ScrollBarAsNeeded)
        sc.viewport().setAutoFillBackground(False)
        inner.setAutoFillBackground(False)
        sc.setStyleSheet("QScrollArea { background: transparent; }")
        return sc

    def _build_topbar(self):
        bar = QFrame()
        bar.setObjectName("topbar")
        h = QHBoxLayout(bar)
        h.setContentsMargins(18, 12, 18, 12)
        h.setSpacing(10)

        # 标题：英文名做大、中文名做小（2026-12-24 定名 MolPredict）
        # 用 QHBoxLayout 拼两个 QLabel 而不是一个串「MolPredict 分子式预测」——
        # 两者字号不同，一个 QLabel 只能设一种样式。
        tbox = QWidget()
        tl = QHBoxLayout(tbox)
        tl.setContentsMargins(0, 0, 0, 0)
        tl.setSpacing(7)
        title = QLabel("MolPredict")
        title.setObjectName("appTitle")
        tl.addWidget(title)
        sub = QLabel("分子式预测")
        sub.setObjectName("appSub")
        tl.addWidget(sub)
        # 两个标签基线对齐（大字号和小字号并排时默认顶上对齐，看着会偏）
        tl.setAlignment(sub, Qt.AlignBottom)
        tl.setAlignment(title, Qt.AlignBottom)
        h.addWidget(tbox)
        h.addSpacing(12)

        h.addWidget(QLabel("m/z"))
        self.mz_edit = QLineEdit()
        # ⚠️ 占位符不能写成一串纯数字（2026-12-24 截图发现）
        # ------------------------------------------------
        # 原来写 "317.0564"。空态且输入框有焦点时，光标正好压在
        # 第一位数字上，渲染出来像 "17.0564" —— 截图里就是这样，
        # 看着像首位被裁掉了。加上「例」字，光标落在「例」前面，
        # 即使叠上也一眼能看出那是提示而不是真实输入。
        self.mz_edit.setPlaceholderText("例 317.0564")
        # 132 → 124（2026-12-25）：把 8px 让给文件名标签。
        # 最长的实际输入是 8 位（「114.0662」），字体宽约 62px，
        # 124 仍有一倍余量。
        self.mz_edit.setFixedWidth(124)
        self.mz_edit.setObjectName("mzEdit")
        self.mz_edit.returnPressed.connect(self._on_analyze)
        h.addWidget(self.mz_edit)

        h.addSpacing(14)
        self.rb_pos = QRadioButton("POS")
        self.rb_neg = QRadioButton("NEG")
        self.rb_pos.setChecked(True)
        grp = QButtonGroup(self)
        grp.addButton(self.rb_pos)
        grp.addButton(self.rb_neg)
        self.rb_pos.toggled.connect(self._on_polarity_changed)
        h.addWidget(self.rb_pos)
        h.addWidget(self.rb_neg)

        # ── 两个文件通道：样品 + 空白（2026-12-25）──────────────────
        # 🚨 为什么不做成「一个按钮 + 一个可选的第二个文件」
        # ------------------------------------------------
        # 泰哥的原话：「选择文件的时候提供 2 个通道，1 个是样品通道，
        # 1 个是 blank 通道，这两个都不是必选项，尤其是 blank。」
        #
        # 分成两个并列通道，是因为它们的**角色不同**，不是主次关系：
        # 样品 = 要分析的对象，空白 = 用来对照的证据。做成「主文件 + 附加
        # 文件」的话，用户会以为空白是给样品服务的补丁，容易在换样品时
        # 忘了换空白 —— 那正好是最容易出错的地方（拿 A 批的空白去对比
        # B 批的样品，结论一定是错的，而且看不出来）。
        # 两个并列通道 + 各自独立清除，用户换任何一个都得自己动手，
        # 这个「必须动手」本身就是一次提醒。
        #
        # ⚠️ 顶部空间不够（2026-12-25）
        # ------------------------
        # 原来一行放了标题、m/z、极性、文件、加合物、ppm、分析按钮，
        # 再加一个通道会挤到看不见。所以文件这块收成一个竖向的
        # 双行小面板，只占一列的宽度。
        filebox = QWidget()
        fv = QVBoxLayout(filebox)
        fv.setContentsMargins(0, 0, 0, 0)
        fv.setSpacing(2)

        self.file_btn, self.file_label, self.clear_btn = self._file_row(
            fv, "样品", "选样品…", self._on_pick_file,
            placeholder="未选文件（只按质量推断）")
        self.blank_btn, self.blank_label, self.blank_clear = self._file_row(
            fv, "空白", "选空白…", self._on_pick_blank,
            placeholder="未选（不做空白比对）")
        h.addWidget(filebox)

        h.addStretch(1)

        # 高级：加合物 + ppm
        h.addWidget(QLabel("加合物"))
        self.adduct_box = QComboBox()
        # 🚨 150 → 110（2026-12-25 双通道加进来之后）
        # ----------------------------------------
        # 加了空白通道后顶部需要 1320px，而窗口宽 1180 —— 差 140px，
        # 结果是「样品」「空白」两个标签被挤成竖排（截图里就是
        # 「样/品」上下两行）。实测最长的加合物是 `[M+NH4]+`（8 字符），
        # sizeHint 只要 97px，150 是白留的 53px。
        # 收紧到 110 之后 sizeHint 仍有富余，且两行文件通道能摆平。
        self.adduct_box.setFixedWidth(110)
        h.addWidget(self.adduct_box)

        h.addSpacing(6)
        h.addWidget(QLabel("±ppm"))
        self.ppm_box = QComboBox()
        # ⚠️ 最高档放在 30（2026-12-24 泰哥要求）
        # 30 ppm 以上不再提供选项 —— 评分曲线在 30 ppm 处已经归零，
        # 再往后放容差只会把明显不可能的质量都纳进来当候选，
        # 于排序无益，只是把候选表塞满。
        self.ppm_box.addItems(["3", "5", "10", "20", "30"])
        self.ppm_box.setCurrentText("5")
        self.ppm_box.setFixedWidth(64)
        self.ppm_box.setToolTip(
            "质量容差。超过 30 ppm 的偏差不算合理候选，故不提供更大档位"
        )
        h.addWidget(self.ppm_box)

        h.addSpacing(12)
        self.go_btn = QPushButton("分析")
        self.go_btn.setObjectName("goBtn")
        self.go_btn.clicked.connect(self._on_analyze)
        h.addWidget(self.go_btn)

        self._on_polarity_changed()
        return bar

    def _file_row(self, parent_layout, tag, btn_text, on_click,
                  placeholder=""):
        """造一行「标签 + 按钮 + 文件名 + 清除」。

        样品和空白两个通道长得一样，所以抽出来 —— 但它们的**角色不同**，
        所以按钮文字、占位文字、状态各自独立。返回 (按钮, 文件名标签, 清除按钮)。

        ⚠️ 文件名标签设了固定宽度而不是最小宽度（2026-12-25）
        ------------------------------------------------
        两行并排时如果每行都按内容撑开，上下两行的文件名长度不一样，
        标签宽度就不一样，「样品」「空白」两个前缀会对不齐 —— 看着像
        两套没做完的控件。固定宽度让两行右侧严格对齐。
        """
        row = QWidget()
        rl = QHBoxLayout(row)
        rl.setContentsMargins(0, 0, 0, 0)
        rl.setSpacing(6)

        lab = QLabel(tag)
        lab.setObjectName("fileTag")
        lab.setFixedWidth(30)
        # 🚨 必须显式关掉换行机会（2026-12-25）
        # ---------------------------------
        # 顶部空间不够时，QLabel 会把「样品」折成「样 / 品」两行 ——
        # 截图里就是这样，两个通道的前缀各自竖着排，整行高度被撑到
        # 84px，看着像排版坏了。setFixedWidth(30) 只管宽度不管换行，
        # 「样品」两个汉字在 30px 里本来就够（各 12px），只有在整体
        # 被压缩时才会折。所以把最小宽度也钉死，让它宁可被裁也不折。
        lab.setMinimumWidth(30)
        rl.addWidget(lab, 0)

        btn = QPushButton(btn_text)
        btn.setObjectName("ghostBtn")
        btn.clicked.connect(on_click)
        rl.addWidget(btn)

        name = QLabel(placeholder)
        name.setObjectName("fileLabel")
        # 140 → 148（2026-12-25）
        # 「未选文件（只按质量推断）」实测字宽 144px，固定 140 会把
        # 末尾「断）」两个字符裁掉一半 —— 截图里那句看着像没写完。
        # 加到 148 留 4px 余量。多出来的 8px 从 mz 输入框
        # （132→124，8 位 m/z 仍够）匀过来，总宽不变。
        name.setFixedWidth(148)
        rl.addWidget(name)

        clr = QToolButton()
        clr.setText("✕")
        clr.setToolTip(f"清除已选的{tag}文件")
        clr.setObjectName("clearBtn")
        clr.hide()
        clr.clicked.connect(
            self._on_clear_file if tag == "样品" else self._on_clear_blank)
        rl.addWidget(clr)

        parent_layout.addWidget(row)
        return btn, name, clr

    def _build_left(self):
        wrap = QWidget()
        wrap.setObjectName("leftPane")
        v = QVBoxLayout(wrap)
        v.setContentsMargins(14, 14, 8, 14)
        v.setSpacing(12)

        # —— 结论卡片 ——
        self.concl_card = QFrame()
        self.concl_card.setObjectName("conclCard")
        cv = QVBoxLayout(self.concl_card)
        cv.setContentsMargins(18, 16, 18, 16)
        cv.setSpacing(6)

        head = QHBoxLayout()
        head.setSpacing(8)
        self.rel_badge = QLabel("—")
        self.rel_badge.setObjectName("relBadge")
        self.rel_badge.setAlignment(Qt.AlignCenter)
        head.addWidget(self.rel_badge)
        head.addStretch(1)
        cv.addLayout(head)

        self.top_formula = QLabel("—")
        self.top_formula.setObjectName("topFormula")
        self.top_formula.setTextInteractionFlags(Qt.TextSelectableByMouse)
        cv.addWidget(self.top_formula)

        self.top_conf = QLabel("")
        self.top_conf.setObjectName("topConf")
        cv.addWidget(self.top_conf)

        # —— 评分板（2026-12-23 泰哥要求：不要只说「高可信」）——
        # 这块是软件的「门面」：分析完第一眼就看这里。
        # 一行大分数 + 五星 + 四条分项，比一个「高可信」标签说得清楚得多。
        self.score_board = ScoreBoard()
        cv.addWidget(self.score_board)

        self.rel_note = QLabel("")
        self.rel_note.setObjectName("relNote")
        self.rel_note.setWordWrap(True)
        cv.addWidget(self.rel_note)

        v.addWidget(self.concl_card)
        self._show_empty_state()

        # —— 污染诊断（2026-12-24 加）——
        # 放在评分板之后、依据之前：如果这个峰根本就是污染物，
        # 后面的分子式候选全都没有意义，必须先看到这一条。
        self.pollute_card = QFrame()
        self.pollute_card.setObjectName("polluteCard")
        pv = QVBoxLayout(self.pollute_card)
        pv.setContentsMargins(14, 11, 14, 11)
        pv.setSpacing(6)
        self.pollute_title = QLabel("干扰诊断")
        self.pollute_title.setObjectName("polluteTitle")
        pv.addWidget(self.pollute_title)
        self.pollute_body = QLabel("")
        self.pollute_body.setObjectName("polluteBody")
        self.pollute_body.setWordWrap(True)
        self.pollute_body.setTextInteractionFlags(Qt.TextSelectableByMouse)
        pv.addWidget(self.pollute_body)
        # 「去干扰库查这个 m/z」的快捷按钮
        pbtn_row = QHBoxLayout()
        pbtn_row.setContentsMargins(0, 2, 0, 0)
        self.pollute_btn = QPushButton("在干扰库里查这个 m/z")
        self.pollute_btn.setObjectName("ghostBtn")
        self.pollute_btn.clicked.connect(self._on_query_contaminant)
        pbtn_row.addWidget(self.pollute_btn)
        pbtn_row.addStretch(1)
        pv.addLayout(pbtn_row)
        self.pollute_card.hide()
        v.addWidget(self.pollute_card)

        # —— 依据摘要 ——
        # 用 QGridLayout 真实控件，不用 QLabel 富文本（见 _render_evidence）
        self.evid_card = QFrame()
        self.evid_card.setObjectName("card")
        self.evid_outer = QVBoxLayout(self.evid_card)
        self.evid_outer.setContentsMargins(16, 13, 16, 13)
        self.evid_outer.setSpacing(7)
        t = QLabel("依据")
        t.setObjectName("cardTitle")
        self.evid_outer.addWidget(t)
        # 放一个容器，每次渲染时清空重建
        self.evid_body = QWidget()
        self.evid_grid = QGridLayout(self.evid_body)
        self.evid_grid.setContentsMargins(0, 0, 0, 0)
        self.evid_grid.setHorizontalSpacing(10)
        self.evid_grid.setVerticalSpacing(5)
        self.evid_grid.setColumnStretch(1, 1)
        self.evid_outer.addWidget(self.evid_body)
        self._evid_placeholder = QLabel("还没有分析结果")
        self._evid_placeholder.setObjectName("evidBody")
        self._evid_placeholder.setWordWrap(True)
        self.evid_grid.addWidget(self._evid_placeholder, 0, 0, 1, 2)
        v.addWidget(self.evid_card)

        # —— 警告 ——
        self.warn_box = QFrame()
        self.warn_box.setObjectName("warnBox")
        wv = QVBoxLayout(self.warn_box)
        wv.setContentsMargins(14, 11, 14, 11)
        wv.setSpacing(6)
        self.warn_title = QLabel("⚠ 需要注意")
        self.warn_title.setObjectName("warnTitle")
        wv.addWidget(self.warn_title)
        self.warn_body = QLabel("")
        self.warn_body.setObjectName("warnBody")
        self.warn_body.setWordWrap(True)
        self.warn_body.setTextInteractionFlags(Qt.TextSelectableByMouse)
        wv.addWidget(self.warn_body)
        self.warn_box.hide()
        v.addWidget(self.warn_box)

        v.addStretch(1)

        # —— 复制 ——
        self.copy_btn = QPushButton("复制完整结果到剪贴板")
        self.copy_btn.setObjectName("ghostBtn")
        self.copy_btn.clicked.connect(self._on_copy)
        self.copy_btn.setEnabled(False)
        v.addWidget(self.copy_btn)

        return wrap

    def _build_right(self):
        wrap = QWidget()
        v = QVBoxLayout(wrap)
        v.setContentsMargins(8, 14, 14, 14)
        v.setSpacing(10)

        self.tabs = QTabWidget()
        self.tabs.setObjectName("mainTabs")

        # --- Tab 1 候选式 ---
        t1 = QWidget()
        l1 = QVBoxLayout(t1)
        l1.setContentsMargins(10, 10, 10, 10)
        l1.setSpacing(8)
        self.cand_hint = QLabel(
            "选中任意一行，下面会列出这个分子式对应的全部可能化合物。")
        self.cand_hint.setObjectName("hint")
        l1.addWidget(self.cand_hint)

        # 上下两块（2026-12-23 泰哥要求）
        # ------------------------------------------------------------
        # 原来第 7 列写「【氨基酸】 L-tyrosine 等 5 个」，但 460px 只放得下
        # 第一个名字，剩下的 4 个只能在 tooltip 里看 —— 等于藏起来了。
        # 现在把「同一个分子式的全部候选化合物」单独做成下面这张表，
        # 一个不漏地列出来。
        #
        # 🚨 布局不用 QSplitter（第一版试过，截图打回来了）
        # --------------------------------------------------
        # 第一版用 QSplitter 上下分，初始 sizes=[430,150]。实际渲染时
        # 下方表被拉到 ~300px、还只显示 4 行半要滚动，而上方主表大片空白。
        # 原因：splitter 的初始 sizes 会被后续 resize 改写，而且两张表
        # 都想按 sizeHint 撑高，谁都没有先天的「该多大」。
        #
        # 现在改成：**下方表按内容定死高度**（库里每式最多 5 个候选，
        # 所以最多 5 行），剩下的全给主表。主表可能有 30 行候选式，
        # 它才是需要滚动空间的那个。下方表如果只有 1 个候选，就很矮 ——
        # 这是对的，自适应。

        self.table = QTableWidget(0, 7)
        self.table.setHorizontalHeaderLabels(
            ["#", "分子式", "质量偏差 ppm", "RDBE", "相对领先", "碎片吻合",
             "化合物类别"]
        )
        self.table.verticalHeader().setVisible(False)
        self.table.setSelectionBehavior(QAbstractItemView.SelectRows)
        self.table.setSelectionMode(QAbstractItemView.SingleSelection)
        self.table.setEditTriggers(QAbstractItemView.NoEditTriggers)
        self.table.setAlternatingRowColors(True)
        self.table.setShowGrid(False)
        # 🚨 列宽改法（2026-12-23 泰哥截图「看起来怪怪的」）
        # ------------------------------------------------------
        # 原来的问题：7 列宽加起来 1000px，而右栏可视区只有 842px，
        # 溢出 158px → 底部冒出横向滚动条，右侧「化合物类别」被切掉一半，
        # 表头还跟着滚动条一起错位。截图里就是这个样子。
        #
        # 现在的做法：
        #   ① 前 6 列**按内容定宽**（够用就行），
        #   ② 第 7 列用 Stretch 吃掉所有剩余宽度 —— 它本来就是
        #      最灵活的一列（内容长短差别大），让它自己适应窗口比
        #      写死像素合理。用户拉大窗口时它跟着变宽，也不会再溢出。
        #
        # ⚠️ 之前注释说「Stretch 会把第 6 列压扁」——那是第 6 列也
        #    参与 Stretch 时的老问题。现在只有最后一列 Stretch，
        #    前面的全 Fixed，不存在互相挤。**没有横向滚动条**是硬指标。
        hh = self.table.horizontalHeader()
        hh.setSectionResizeMode(0, QHeaderView.Fixed)
        self.table.setColumnWidth(0, 44)
        hh.setSectionResizeMode(1, QHeaderView.Fixed)
        self.table.setColumnWidth(1, 116)
        for i in (2, 3, 4, 5):
            hh.setSectionResizeMode(i, QHeaderView.Fixed)
        self.table.setColumnWidth(2, 104)
        self.table.setColumnWidth(3, 58)
        # 第 4 列：列头从「置信度」改成「相对领先」（2026-12-24）
        # 多了一个汉字，76px 会挤到换行/截断，补到 84px
        self.table.setColumnWidth(4, 84)
        # 第 6 列：`67% · 0.67` 至少要 118px 才不会挤成一团
        self.table.setColumnWidth(5, 122)
        # 第 7 列（化合物类别）吃掉剩余 —— 不设死宽度，否则窗口一窄就溢出
        hh.setSectionResizeMode(6, QHeaderView.Stretch)
        # 每一列的表头和单元格对齐都要显式指定，一列都不能漏 ——
        # Qt 表头默认居中、单元格默认左对齐，漏掉一列就是一行错位。
        # 文字列左、数字列右、编号列居中。
        self._set_col_aligns(self.table, [
            Qt.AlignCenter,                              # 0  #
            Qt.AlignLeft | Qt.AlignVCenter,              # 1  分子式
            Qt.AlignRight | Qt.AlignVCenter,             # 2  质量偏差 ppm
            Qt.AlignCenter,                              # 3  RDBE
            Qt.AlignRight | Qt.AlignVCenter,             # 4  相对领先
            Qt.AlignRight | Qt.AlignVCenter,             # 5  碎片吻合
            Qt.AlignLeft | Qt.AlignVCenter,              # 6  化合物类别
        ])
        self.table.itemSelectionChanged.connect(self._on_candidate_selected)
        # 主表的行高也收紧一点（默认 30px 在 30 行时太占地方）
        self.table.verticalHeader().setDefaultSectionSize(26)
        l1.addWidget(self.table, 1)

        # —— 下面的「可能的化合物」明细表 ——
        comp_box = QWidget()
        cb = QVBoxLayout(comp_box)
        cb.setContentsMargins(0, 4, 0, 0)
        cb.setSpacing(4)
        self.comp_title = QLabel("可能的化合物")
        self.comp_title.setObjectName("compTitle")
        cb.addWidget(self.comp_title)

        # 6 列：加了「中文名」在「名称」右侧（2026-12-23 泰哥要求 ②C）
        self.comp_table = QTableWidget(0, 6)
        self.comp_table.setHorizontalHeaderLabels(
            ["#", "名称", "中文名", "类别", "其他名称", "来源"]
        )
        self.comp_table.verticalHeader().setVisible(False)
        self.comp_table.setSelectionBehavior(QAbstractItemView.SelectRows)
        self.comp_table.setSelectionMode(QAbstractItemView.SingleSelection)
        self.comp_table.setEditTriggers(QAbstractItemView.NoEditTriggers)
        self.comp_table.setAlternatingRowColors(True)
        self.comp_table.setShowGrid(False)
        # 行高压到 24px：最多 5 行，不需要那么松
        self.comp_table.verticalHeader().setDefaultSectionSize(24)
        ch = self.comp_table.horizontalHeader()
        # 🚨 同样是列宽溢出（2026-12-23 泰哥截图）
        # 原来 36+280+150+120+240+100 = 926px，可视区 828px，溢出 98px，
        # 底部一条横向滚动条 + 右侧「来源」列被切掉。
        #
        # 改法：只有「名称」「其他名称」两列参与伸缩，其余按内容定宽。
        # 名称列用 Stretch 而不是 Interactive —— 化合物名最长能有 50 多个
        # 字符，让它吃掉多余宽度最合理，也不会溢出。
        ch.setSectionResizeMode(0, QHeaderView.Fixed)
        self.comp_table.setColumnWidth(0, 38)
        ch.setSectionResizeMode(1, QHeaderView.Stretch)
        # 中文名列固定 118px：中文名普遍 2~12 字，够用且整齐。
        # 用 Interactive 的话不同行长度不一，表看起来会参差不齐。
        ch.setSectionResizeMode(2, QHeaderView.Fixed)
        self.comp_table.setColumnWidth(2, 118)
        ch.setSectionResizeMode(3, QHeaderView.Fixed)
        self.comp_table.setColumnWidth(3, 96)
        ch.setSectionResizeMode(4, QHeaderView.Stretch)
        ch.setSectionResizeMode(5, QHeaderView.Fixed)
        self.comp_table.setColumnWidth(5, 88)
        # 表头对齐：6 列全部显式指定（漏一列就是一行错位）
        self._set_col_aligns(self.comp_table, [
            Qt.AlignCenter,                              # 0  #
            Qt.AlignLeft | Qt.AlignVCenter,              # 1  名称
            Qt.AlignLeft | Qt.AlignVCenter,              # 2  中文名
            Qt.AlignLeft | Qt.AlignVCenter,              # 3  类别
            Qt.AlignLeft | Qt.AlignVCenter,              # 4  其他名称
            Qt.AlignLeft | Qt.AlignVCenter,              # 5  来源
        ])
        cb.addWidget(self.comp_table)
        comp_box.setMinimumHeight(90)
        # 🚨 布局最终方案：QSplitter + 显示后再设尺寸（第四版）
        # ----------------------------------------------------------
        # 前三版全部失败，都记在这里，避免下次再试一遍：
        #
        # 第一版 QSplitter + setSizes([430,150])：显示前调用，被布局改写，
        #   下方表被拉到 300px 只显示 4 行半 + 滚动条。
        # 第二版 上方表 stretch=1 + 下方表 setFixedHeight：下方表会被推到
        #   最底部，中间一整块空白（截图 70_ui3_0 第一版）。
        # 第三版 上方表 setMaximumHeight + 下方表 QSizePolicy.Maximum：
        #   上方表被压成 1 行还带滚动条（截图 70_ui3_0 第二版）。
        #
        # 根本原因：QTableWidget 的 sizeHint 是常量、与行数无关，
        # 两个都想要「按行数」的布局管理器一定会打起来。
        # QSplitter 是唯一能让「谁多占」由用户决定的做法，
        # **但 setSizes 必须在 show() 之后调用**才不会被覆盖。
        split = QSplitter(Qt.Vertical)
        split.setChildrenCollapsible(False)
        split.addWidget(self.table)
        split.addWidget(comp_box)
        split.setStretchFactor(0, 3)
        split.setStretchFactor(1, 1)
        self._cand_split = split
        l1.addWidget(split, 1)
        # 初始高度按 3 行算，出结果后由 _fit_comp_table() 按实际行数重算
        self._fit_comp_table(3)
        self.tabs.addTab(t1, "候选式")

        # --- Tab 2 RDBE 解析（2026-12-23 泰哥定案单开一页）---
        #
        # 🚨 这一页的定位：不是「第四个证据」，是「候选的体检报告」
        # ------------------------------------------------------
        # 泰哥原本想设计成 m/z / RDBE / 同位素 / MS2 四大块并列。
        # 但那三块都有独立数据来源（都是测出来的），RDBE 是**算出来的** ——
        # 给定分子式，它没提供任何新信息。
        #
        # 实测证据：m/z 760.5851 的 30 个候选里，正确答案 PC 34:1 和
        # 错误答案 C38H81N9S3 的 RDBE 都是 3.0，凭 RDBE 完全分不开。
        #
        # 所以泰哥最后定成：RDBE 只做两件事 ——
        #   ① 剔除不合理的分子式（配合其他化学规则一起削候选）
        #   ② 判断脂质双键数（骨架固定时，这是能算出具体数字的）
        # 这一页就按这两件事组织，不做「RDBE 支持谁」的打分展示。
        t_rdbe = QWidget()
        lr = QVBoxLayout(t_rdbe)
        lr.setContentsMargins(10, 10, 10, 10)
        lr.setSpacing(8)

        self.rdbe_title = QLabel("RDBE 解析")
        self.rdbe_title.setObjectName("cardTitle")
        lr.addWidget(self.rdbe_title)

        self.rdbe_intro = QLabel("")
        self.rdbe_intro.setObjectName("hint")
        self.rdbe_intro.setWordWrap(True)
        lr.addWidget(self.rdbe_intro)

        # ── 第一块：剔除账本 ──
        self.rdbe_prune_lbl = QLabel("① 剔除了哪些不合理的分子式")
        self.rdbe_prune_lbl.setObjectName("subTitle")
        lr.addWidget(self.rdbe_prune_lbl)

        self.rdbe_prune_note = QLabel("")
        self.rdbe_prune_note.setObjectName("hint")
        self.rdbe_prune_note.setWordWrap(True)
        lr.addWidget(self.rdbe_prune_note)

        # 3 列：原因 / 个数 / 为什么不可能
        #
        # ⚠️ 第 3 列是长句子，必须左对齐（2026-12-23）
        #    _style_small_table 的默认是「首列居中、其余右对齐」，
        #    那是给全数字小表用的。这里第 3 列是「价键都不满足，这种分子不存在」
        #    这种长句，右对齐会让句尾贴在最右边、句首悬空，读起来很别扭。
        self.rdbe_prune_table = QTableWidget(0, 3)
        self.rdbe_prune_table.setHorizontalHeaderLabels(
            ["剔除原因", "个数", "为什么这样判"])
        self._style_small_table(
            self.rdbe_prune_table, [150, 64, 372],
            aligns=[Qt.AlignLeft | Qt.AlignVCenter,
                    Qt.AlignRight | Qt.AlignVCenter,
                    Qt.AlignLeft | Qt.AlignVCenter])
        lr.addWidget(self.rdbe_prune_table)

        # ── 第二块：脂质双键解码 ──
        self.rdbe_lipid_lbl = QLabel("② 脂质双键数解码")
        self.rdbe_lipid_lbl.setObjectName("subTitle")
        lr.addWidget(self.rdbe_lipid_lbl)

        self.rdbe_lipid_note = QLabel("")
        self.rdbe_lipid_note.setObjectName("hint")
        self.rdbe_lipid_note.setWordWrap(True)
        lr.addWidget(self.rdbe_lipid_note)

        # 6 列：候选名次 / 分子式 / 脂质 / RDBE / 减骨架 / 链双键
        #
        # ⚠️ 这个表混合了文字列和数字列，不能走默认的「全右对齐」（2026-12-23）
        #    分子式、`PC 34:1` 都是文字，右对齐会让左边参差；
        #    名次/数字居中，一眼能竖着扫下来比大小。
        self.rdbe_lipid_table = QTableWidget(0, 6)
        self.rdbe_lipid_table.setHorizontalHeaderLabels(
            ["名次", "分子式", "识别为", "RDBE", "减骨架", "链双键数"])
        self._style_small_table(
            self.rdbe_lipid_table, [48, 108, 108, 56, 64, 88],
            aligns=[Qt.AlignCenter,
                    Qt.AlignLeft | Qt.AlignVCenter,
                    Qt.AlignLeft | Qt.AlignVCenter,
                    Qt.AlignCenter,
                    Qt.AlignCenter,
                    Qt.AlignCenter])
        lr.addWidget(self.rdbe_lipid_table)

        # ── 第三块：Top1 拆解（沿用原来的详细解析）──
        self.rdbe_break_lbl = QLabel("③ Top1 的不饱和度拆解")
        self.rdbe_break_lbl.setObjectName("subTitle")
        lr.addWidget(self.rdbe_break_lbl)

        self.rdbe_detail = QTextEdit()
        self.rdbe_detail.setReadOnly(True)
        self.rdbe_detail.setObjectName("monoBox")
        lr.addWidget(self.rdbe_detail, 1)

        self.tabs.addTab(t_rdbe, "RDBE")
        # 空态：还没分析时这一页也要有话说，不能三块都空着
        self._clear_rdbe()
        self.rdbe_intro.setText(
            "这一页做两件事：① 用 RDBE 把物理上不成立的分子式剔掉；"
            "② 在能识别骨架时（磷脂、甘油酯、脂肪酸）反推链上双键数。"
            "分析一个峰之后这里会有内容。")

        # --- Tab 3 同位素 ---
        t2 = QWidget()
        l2 = QVBoxLayout(t2)
        l2.setContentsMargins(10, 10, 10, 10)
        l2.setSpacing(8)
        self.iso_title = QLabel("同位素实测 vs 理论")
        self.iso_title.setObjectName("cardTitle")
        l2.addWidget(self.iso_title)
        self.iso_bar = IsotopeBar()
        l2.addWidget(self.iso_bar)

        # 🚨 从 QTextEdit 改成真表格（2026-12-23 泰哥截图「看起来怪怪的」）
        # ------------------------------------------------------------------
        # 原来这里是把数字用 `f"{'标记':<8}{'实测 m/z':>13}..."` 这种
        # **空格补位**拼成一段等宽文本塞进 QTextEdit。问题：
        #   ① 中文字符在等宽字体里仍占 2 个英文字符宽，`标注` 和
        #      `实测 m/z` 的宽度预算完全不一样，第二行就歪了；
        #   ② QTextEdit 里没法选中单列、没法排序、没法对齐；
        #   ③ 截图里看到的「实测 m/z」和下面的数字差半个字，
        #      就是补位算错的结果。
        #
        # 现在改成两张 QTableWidget：
        #   上表「实测同位素」—— 标记 / m/z / 相对强度 / ppm 偏差
        #   下表「理论 vs 实测」—— 标记 / 理论强度 / 实测 / 倍数
        # 数字列统一右对齐，标记列居中，表头同对齐，行列都是真控件对齐。
        self.iso_lbl_obs = QLabel("实测同位素")
        self.iso_lbl_obs.setObjectName("subTitle")
        l2.addWidget(self.iso_lbl_obs)

        self.iso_obs_note = QLabel("")
        self.iso_obs_note.setObjectName("hint")
        l2.addWidget(self.iso_obs_note)

        self.iso_obs_table = QTableWidget(0, 4)
        self.iso_obs_table.setHorizontalHeaderLabels(
            ["标记", "实测 m/z", "相对强度", "ppm 偏差"])
        self._style_small_table(self.iso_obs_table, [56, 104, 96, 88])
        l2.addWidget(self.iso_obs_table)

        self.iso_lbl_theo = QLabel("理论同位素")
        self.iso_lbl_theo.setObjectName("subTitle")
        l2.addWidget(self.iso_lbl_theo)

        self.iso_theo_table = QTableWidget(0, 4)
        self.iso_theo_table.setHorizontalHeaderLabels(
            ["标记", "理论强度", "实测", "实测/理论"])
        self._style_small_table(self.iso_theo_table, [56, 96, 88, 96])
        l2.addWidget(self.iso_theo_table)

        # 结论行（✓ 吻合 / ⚠ 对不上）单独一个 QLabel，不再混在文本里
        self.iso_verdict = QLabel("")
        self.iso_verdict.setObjectName("verdict")
        self.iso_verdict.setWordWrap(True)
        l2.addWidget(self.iso_verdict)
        l2.addStretch(1)
        self.tabs.addTab(t2, "同位素")

        # --- Tab 3 二级谱 ---
        t3 = QWidget()
        l3 = QVBoxLayout(t3)
        l3.setContentsMargins(10, 10, 10, 10)
        l3.setSpacing(8)
        self.ms2_title = QLabel("二级谱")
        self.ms2_title.setObjectName("cardTitle")
        l3.addWidget(self.ms2_title)

        # 谱图（自绘棒状图）—— 表格在下面，图和表配合：
        # 图看整体匹配情况，表看具体数值
        self.ms2_plot = SpectrumPlot()
        l3.addWidget(self.ms2_plot)

        # 五列：m/z / 强度 / 解释（含子式）/ 中性丢失 / 角色
        # 2026-12-22 泰哥要求：
        #   ① 整张谱都列出来（母离子凭什么不能出现？说清角色就行）
        #   ② 每个碎片写出对应分子式
        self.ms2_table = QTableWidget(0, 5)
        self.ms2_table.setHorizontalHeaderLabels(
            ["m/z", "相对强度", "解释（碎片离子式）", "中性丢失", "这个峰是什么"])
        self.ms2_table.verticalHeader().setVisible(False)
        self.ms2_table.setEditTriggers(QAbstractItemView.NoEditTriggers)
        self.ms2_table.setAlternatingRowColors(True)
        self.ms2_table.setShowGrid(False)
        mh = self.ms2_table.horizontalHeader()
        mh.setSectionResizeMode(0, QHeaderView.Fixed)
        mh.setSectionResizeMode(1, QHeaderView.Fixed)
        mh.setSectionResizeMode(2, QHeaderView.Fixed)
        mh.setSectionResizeMode(3, QHeaderView.Fixed)
        mh.setSectionResizeMode(4, QHeaderView.Stretch)
        self.ms2_table.setColumnWidth(0, 92)
        self.ms2_table.setColumnWidth(1, 82)
        self.ms2_table.setColumnWidth(2, 132)
        self.ms2_table.setColumnWidth(3, 110)
        # 5 列表头全部显式指定 —— 不指定就是居中，和内容左对齐打架
        self._set_col_aligns(self.ms2_table, [
            Qt.AlignRight | Qt.AlignVCenter,             # 0  m/z
            Qt.AlignRight | Qt.AlignVCenter,             # 1  相对强度
            Qt.AlignCenter,                              # 2  解释
            Qt.AlignCenter,                              # 3  中性丢失
            Qt.AlignLeft | Qt.AlignVCenter,              # 4  这个峰是什么
        ])
        l3.addWidget(self.ms2_table, 1)
        self.tabs.addTab(t3, "二级谱")

        # --- Tab 4 加合物 ---
        t4 = QWidget()
        l4 = QVBoxLayout(t4)
        l4.setContentsMargins(10, 10, 10, 10)
        l4.setSpacing(8)
        hint4 = QLabel(
            "换个加合物假设，中性质量和候选式会完全不同。"
            "如果当前结果的依据对不上，先来这里看看是不是加合物选错了。"
        )
        hint4.setObjectName("hint")
        hint4.setWordWrap(True)
        l4.addWidget(hint4)
        self.adduct_table = QTableWidget(0, 5)
        self.adduct_table.setHorizontalHeaderLabels(
            ["加合物", "中性质量", "候选数", "Top1", "说明"]
        )
        self.adduct_table.verticalHeader().setVisible(False)
        self.adduct_table.setEditTriggers(QAbstractItemView.NoEditTriggers)
        self.adduct_table.setAlternatingRowColors(True)
        self.adduct_table.setShowGrid(False)
        ah = self.adduct_table.horizontalHeader()
        ah.setSectionResizeMode(0, QHeaderView.Fixed)
        self.adduct_table.setColumnWidth(0, 120)
        ah.setSectionResizeMode(1, QHeaderView.Fixed)
        self.adduct_table.setColumnWidth(1, 110)
        ah.setSectionResizeMode(2, QHeaderView.Fixed)
        self.adduct_table.setColumnWidth(2, 80)
        ah.setSectionResizeMode(3, QHeaderView.Fixed)
        self.adduct_table.setColumnWidth(3, 170)
        ah.setSectionResizeMode(4, QHeaderView.Stretch)
        l4.addWidget(self.adduct_table, 1)
        self.tabs.addTab(t4, "加合物假设")

        # --- Tab 5 原始输出 ---
        t5 = QWidget()
        l5 = QVBoxLayout(t5)
        l5.setContentsMargins(10, 10, 10, 10)
        self.raw_out = QTextEdit()
        self.raw_out.setReadOnly(True)
        self.raw_out.setObjectName("monoBox")
        l5.addWidget(self.raw_out)
        self.tabs.addTab(t5, "完整报告")

        # --- Tab 6 干扰查询（2026-12-24 加）---
        # 单独一页而不是塞进「候选式」：查干扰和推分子式是两个动作。
        # 前者可能一天查十几次、不需要选文件，后者要走完整流程。
        # 混在一起会让本来干净的候选表被一堆非目标杂质搅乱。
        try:
            from contaminant_tab import ContaminantTab
            self.contam_tab = ContaminantTab()
            self.contam_tab.mz_picked.connect(self._on_mz_picked_from_lib)
            self.tabs.addTab(self.contam_tab, "干扰查询")
        except Exception:
            # 库文件缺失或模块问题时，不要让整个界面起不来
            self.contam_tab = None

        v.addWidget(self.tabs)
        return wrap

    def _on_mz_picked_from_lib(self, mz: float):
        """在干扰查询页双击某行 → 把 m/z 填进主输入框并切回候选式。"""
        self.mz_edit.setText(f"{mz:.4f}")
        self.mz_edit.setFocus()
        self.mz_edit.selectAll()
        self.tabs.setCurrentIndex(0)
        self._set_status(f"已填入 m/z {mz:.4f}。按回车开始分析，"
                         f"或者先确认这个峰在你的数据里长什么样。")

    def _apply_style(self):
        self.setStyleSheet(self._window_style())

    @staticmethod
    def _dialog_style() -> str:
        """对话框要单独应用的样式（2026-12-24）。

        对话框是独立顶层窗口，不继承主窗口的 setStyleSheet ——
        主窗口的样式只作用于 MainWindow 及其子控件。不单独设的话，
        弹出的确认框会退回 Windows 默认的灰底系统样式，和主界面
        完全两套观感。

        直接复用整张表：主窗口专属的选择器（#topbar、#mzEdit 之类）
        在对话框里匹配不到任何控件，等于没写，不会打架。抽成方法
        而不是复制一份，是为了避免「改了主窗口、忘了对话框」。
        """
        return MainWindow._window_style()

    @staticmethod
    def _window_style(dialog_only: bool = False) -> str:
        return f"""
            QMainWindow, QWidget {{ background: {BG}; color: {TEXT};
                                    font-family: "{FONT_UI}"; font-size: 9pt; }}
            /* ⚠️ 上面那条 QWidget 会把背景刷到每一个 QLabel 上，
               结果卡片里的文字下面出现一条条浅灰底纹。
               QLabel 必须显式透明，卡片底色才透得上来。
               （rel_badge 自带内联样式，不受影响） */
            QLabel {{ background: transparent; }}
            #topbar {{ background: {CARD}; border-bottom: 1px solid {BORDER}; }}
            #appTitle {{ font-size: 13pt; font-weight: 700; color: {TEXT}; }}
            #appSub {{ font-size: 9.5pt; font-weight: 400; color: {MUTED}; }}
            #leftPane {{ background: {BG}; }}

            QLineEdit#mzEdit {{
                font-family: "{FONT_MONO}"; font-size: 12pt; font-weight: 600;
                padding: 5px 8px; border: 1px solid {BORDER}; border-radius: 6px;
                background: #fff; color: {TEXT};
            }}
            QLineEdit#mzEdit:focus {{ border: 1.5px solid {PRIMARY}; }}

            QPushButton#goBtn {{
                background: {PRIMARY}; color: #fff; border: none; border-radius: 6px;
                padding: 7px 26px; font-weight: 600;
            }}
            QPushButton#goBtn:hover {{ background: {PRIMARY_D}; }}
            QPushButton#goBtn:disabled {{ background: #cbd5e1; color: #f8fafc; }}

            QPushButton#ghostBtn {{
                background: #fff; color: {TEXT}; border: 1px solid {BORDER};
                border-radius: 6px; padding: 6px 14px;
            }}
            QPushButton#ghostBtn:hover {{ border-color: {PRIMARY}; color: {PRIMARY}; }}
            QPushButton#ghostBtn:disabled {{ color: #94a3b8; border-color: {BORDER}; }}

            QToolButton#clearBtn {{
                border: none; color: {MUTED}; font-size: 10pt; padding: 2px 6px;
            }}
            QToolButton#clearBtn:hover {{ color: {C_LOW}; }}

            #fileLabel {{ color: {MUTED}; font-size: 9pt; }}
            /* 两个文件通道的前缀标签（2026-12-25）：要和「m/z」「加合物」
               这些普通标签区分开 —— 它是这一行的角色名，不是提示语 */
            #fileTag {{ color: {MUTED}; font-size: 8.5pt; }}
            #status {{ background: {CARD}; border-top: 1px solid {BORDER};
                       color: {MUTED}; padding: 6px 18px; font-size: 8.5pt; }}

            #conclCard {{ background: {CARD}; border: 1px solid {BORDER};
                          border-radius: 10px; }}
            #card {{ background: {CARD}; border: 1px solid {BORDER};
                     border-radius: 10px; }}
            #cardTitle {{ font-weight: 700; color: {MUTED}; font-size: 8.5pt; }}

            #relBadge {{ border-radius: 9px; padding: 3px 14px;
                         font-weight: 700; font-size: 8.5pt; }}

            #topFormula {{ font-family: "{FONT_MONO}"; font-size: 25pt;
                           font-weight: 700; color: {TEXT}; }}
            #topConf {{ color: {MUTED}; font-size: 9pt; }}
            #relNote {{ color: {MUTED}; font-size: 8.5pt; }}
            #evidBody {{ color: {TEXT}; font-size: 9pt; }}
            #evidGroup {{ color: {PRIMARY}; font-size: 8pt; font-weight: 700;
                          letter-spacing: 0.5px; padding-top: 2px; }}
            #evidKey {{ color: {MUTED}; font-size: 8.5pt; }}
            #evidVal {{ color: {TEXT}; font-size: 9pt; }}
            #hint {{ color: {MUTED}; font-size: 8.5pt; }}
            #compTitle {{ color: {TEXT}; font-size: 9pt; font-weight: 700;
                          padding: 4px 2px 2px 2px; }}
            /* 同位素 Tab 的小标题（实测同位素 / 理论同位素）—— 比 cardTitle
               低一级，用深色而不是灰色，因为它们是表格的标题不是分区标签 */
            #subTitle {{ color: {TEXT}; font-size: 9pt; font-weight: 700;
                         padding: 6px 0 2px 0; }}
            /* 结论行：✓ 吻合 / ⚠ 对不上，颜色在代码里按情况设 */
            #verdict {{ font-size: 9pt; padding: 8px 2px 2px 2px; }}

            #warnBox {{ background: #fffbeb; border: 1px solid #fcd34d;
                        border-radius: 10px; }}
            #warnTitle {{ font-weight: 700; color: #92400e; font-size: 8.5pt; }}
            #warnBody {{ color: #78350f; font-size: 8.5pt; }}

            QTabWidget::pane {{ background: {CARD}; border: 1px solid {BORDER};
                                border-radius: 10px; top: -1px; }}
            QTabBar::tab {{ background: transparent; color: {MUTED};
                            padding: 8px 16px; font-size: 9pt;
                            border-bottom: 2px solid transparent; }}
            QTabBar::tab:selected {{ color: {PRIMARY}; font-weight: 700;
                                     border-bottom: 2px solid {PRIMARY}; }}
            QTabBar::tab:hover {{ color: {TEXT}; }}

            QTableWidget {{ background: {CARD}; border: none; font-size: 9pt;
                            alternate-background-color: #f8fafc; }}
            QTableWidget::item {{ padding: 5px 6px; }}
            QTableWidget::item:selected {{ background: #dbeafe; color: {TEXT}; }}
            QHeaderView::section {{ background: #f8fafc; color: {MUTED};
                                    border: none; border-bottom: 1px solid {BORDER};
                                    padding: 7px 6px; font-weight: 600;
                                    font-size: 8.5pt; }}

            QComboBox {{ background: #fff; border: 1px solid {BORDER};
                         border-radius: 5px; padding: 5px 8px; }}
            QComboBox:hover {{ border-color: {PRIMARY}; }}
            QComboBox QAbstractItemView {{ background: #fff; border: 1px solid {BORDER};
                                            selection-background-color: #dbeafe;
                                            selection-color: {TEXT}; }}

            QRadioButton {{ spacing: 6px; }}
            QRadioButton::indicator {{ width: 14px; height: 14px; }}

            QTextEdit#monoBox {{ background: {CARD}; border: 1px solid {BORDER};
                                 border-radius: 8px; font-family: "{FONT_MONO}";
                                 font-size: 9pt; padding: 10px; }}

            QSplitter::handle {{ background: transparent; width: 2px; }}

            /* ── .raw 转换对话框（2026-12-24）──
               对话框是独立顶层窗口，不继承主窗口的 QWidget 全局规则，
               所以这里必须把标题/提示/输入框的样式写全，否则会退回
               Qt 默认的灰底系统样式，和主界面完全不搭。 */
            QDialog {{ background: {BG}; }}
            #dlgTitle {{ font-size: 11pt; font-weight: 700; color: {TEXT}; }}
            #dlgHint {{ color: {MUTED}; font-size: 8.5pt; }}
            #dlgKey {{ color: {MUTED}; font-size: 8.5pt; }}
            #dlgValue {{ color: {TEXT}; font-size: 9pt; font-weight: 600; }}
            #dlgErr {{ color: {C_LOW}; font-size: 8.5pt; }}
            #dlgWarn {{ background: #fffbeb; border: 1px solid #fcd34d;
                        border-radius: 8px; color: #78350f;
                        font-size: 8.5pt; padding: 9px 11px; }}
            #dlgCached {{ background: #f0fdf4; border: 1px solid #86efac;
                          border-radius: 8px; color: #166534;
                          font-size: 8.5pt; padding: 9px 11px; }}
            /* 蓝色：旧结果在别处，用不用由你决定。和绿色的「已经就绪」
               必须区分开 —— 同一种颜色会让人以为「已经好了，点确定就行」，
               而实际上当前选的目录里还没有东西。 */
            #dlgInfo {{ background: #eff6ff; border: 1px solid #93c5fd;
                        border-radius: 8px; color: #1e40af;
                        font-size: 8.5pt; padding: 9px 11px; }}
            #dlgCheck {{ color: {MUTED}; font-size: 8.5pt; }}
            QLineEdit#dlgEdit {{
                font-family: "{FONT_MONO}"; font-size: 8.5pt;
                padding: 5px 8px; border: 1px solid {BORDER}; border-radius: 6px;
                background: #fff; color: {TEXT};
            }}
            QLineEdit#dlgEdit:focus {{ border: 1.5px solid {PRIMARY}; }}
            QProgressBar#dlgBar {{
                background: #e2e8f0; border: none; border-radius: 5px;
            }}
            QProgressBar#dlgBar::chunk {{
                background: {PRIMARY}; border-radius: 5px;
            }}
            QCheckBox::indicator {{ width: 14px; height: 14px; }}
        """

    # ---------------- 事件 ----------------
    def _on_polarity_changed(self):
        pol = "POS" if self.rb_pos.isChecked() else "NEG"
        self.adduct_box.clear()
        for name, desc in solver.ADDUCT_CHOICES[pol]:
            self.adduct_box.addItem(name)
            self.adduct_box.setItemData(
                self.adduct_box.count() - 1, desc, Qt.ToolTipRole
            )
        self.adduct_box.setCurrentText(solver.DEFAULT_ADDUCT[pol])

    def _pick_and_load(self, title: str) -> tuple[str, str]:
        """选文件 + 必要时转换，返回 (原始路径, 可读路径)；取消/失败返回 ("", "")。

        🚨 抽出来给样品和空白两个通道共用（2026-12-25）
        ------------------------------------------
        .raw 要先转成 mzML 才能读，这条路很长（弹窗确认、进度条、缓存判断）。
        空白通道如果另写一套，将来改转换逻辑必然只改一处、忘另一处 ——
        而那种 bug 的表现是「选了 .raw 空白但诊断说空白没信号」，
        看着像判据坏了，实际是路径没走对。

        两个通道的唯一区别是谁来接收结果，所以只把「选 + 转」抽出来，
        「存到哪」留在调用方。
        """
        path, _ = QFileDialog.getOpenFileName(
            self, title, "",
            "质谱数据 (*.raw *.mzXML *.mzxml *.mzML *.mzml *.wiff);;所有文件 (*)",
        )
        if not path:
            return "", ""
        if self._need_convert(path):
            readable = self._convert_with_dialog(path)
            if not readable:
                return "", ""       # 用户取消 / 转换失败，保持原状态不动
            return path, readable
        return path, path

    def _on_pick_file(self):
        path, readable = self._pick_and_load("选择样品数据文件")
        if not path:
            return
        self._set_file(path, readable)
        self._warm_index(readable)

    def _on_pick_blank(self):
        path, readable = self._pick_and_load("选择空白进样数据文件")
        if not path:
            return
        self._set_blank(path, readable)
        self._set_status(
            "已选空白。分析时会拿同一个 m/z 去空白里查一遍 —— "
            "空白里也有这个信号，就说明它不来自样品。")

    @staticmethod
    def _need_convert(path: str) -> bool:
        return os.path.splitext(path)[1].lower() in CONVERT_EXT

    def _convert_with_dialog(self, path: str) -> str:
        """走「确认 → 转换」两步，返回可读文件路径；取消/失败返回空串。

        2026-12-24 泰哥要求：选 .raw 时先弹窗确认 msconvert 和输出位置，
        点确定后有进度条。所以这里不能像原来那样直接把路径塞给
        IndexWarmer —— 转换必须发生在用户知情并且点了确定之后。

        ⚠️ 返回的是**转换后的 mzML 路径**，不是原始 .raw（2026-12-24）
        ------------------------------------------------------------------
        原来不管转没转，索引线程拿到的都是 .raw 路径。这在用户自定义了
        输出目录时是个真 bug：ensure_readable 会按「默认目录」重新找产物，
        找不到就再转一遍 —— 用户在弹窗里选的目录等于没用，还白等一轮。
        所以这里把产物路径显式传下去，索引线程直接读它。
        """
        import spectra

        cfg = QSettings("MolPredict", "MolPredict")
        skip = cfg.value("convert/skip_confirm", False, type=bool)
        hit = spectra.cached_readable(path)

        msc = cfg.value("convert/msconvert", "", type=str) or spectra.find_msconvert()
        out_dir = cfg.value("convert/outdir", "", type=str) or spectra.default_convert_dir(path)

        # ① 「不再询问」只在**上次用的那个目录里确实有成品**时才生效
        # 否则用户把默认目录记成了 testdata、但那里的文件被删了，
        # 勾过「不再询问」就再也不会弹窗，直接报「找不到产物」。
        want_now = os.path.join(
            out_dir, os.path.splitext(os.path.basename(path))[0] + spectra.MS_OUT_EXT
        )
        if skip and msc and os.path.exists(msc) and os.path.exists(want_now) \
                and os.path.getsize(want_now) > 0:
            self._set_status("用上次转换好的结果，不用重转。")
            return want_now


        # ② 弹窗确认
        # 注意不再调 mark_cached() 去「改掉整个窗口」—— 那个做法导致用户
        # 改了输出位置界面不跟着变（2026-12-24 泰哥反馈）。现在对话框自己
        # 按输入框内容判断状态，这里只把「默认建议」也就是上次用的输出目录
        # 交给它。
        dlg = RawConvertDialog(path, self)
        if dlg.exec() != QDialog.Accepted or not dlg.ok_clicked:
            return ""

        msc, out_dir = dlg.result_msconvert, dlg.result_out_dir
        spectra.set_msconvert_override(msc)

        # 用户点了「用上次的结果」→ 直接用那个文件，不按输出位置去算
        if dlg.use_cached:
            cached = spectra.cached_readable(path)
            target = os.path.join(
                out_dir,
                os.path.splitext(os.path.basename(path))[0] + spectra.MS_OUT_EXT,
            )
            for cand in (target, cached):
                if cand and os.path.exists(cand) and os.path.getsize(cand) > 0:
                    self._set_status("用的是上次转换的结果。")
                    return cand
            # 两个都没有（弹窗期间被删了）→ 落回转换流程

        want = os.path.join(
            out_dir, os.path.splitext(os.path.basename(path))[0] + spectra.MS_OUT_EXT
        )

        # 选定的输出位置里已有成品 → 不转了
        if os.path.exists(want) and os.path.getsize(want) > 0:
            self._set_status("转换结果已存在，直接使用。")
            return want

        # ③ 真转，带进度条
        worker = ConvertWorker(path, msconvert=msc, out_dir=out_dir)
        pd = ConvertProgressDialog(path, self)
        pd.start(worker)
        if not pd.done_ok:
            if pd.failed_msg:
                self._set_status(f"转换失败：{pd.failed_msg.splitlines()[0][:120]}")
                QMessageBox.warning(self, "转换失败", pd.failed_msg)
            else:
                self._set_status("已取消转换，文件未更换。")
            return ""
        return want

    def _set_file(self, path: str, readable: str = ""):
        self.file_path = path
        self.readable_path = readable or path
        _show_name(self.file_label, path, self.readable_path,
                   "未选文件（只按质量推断）")
        self.clear_btn.show()

    def _on_clear_file(self):
        self.file_path = ""
        self.readable_path = ""
        self.file_label.setText("未选文件（只按质量推断）")
        self.file_label.setToolTip("")
        self.clear_btn.hide()
        self._set_status("已清除文件。现在只用 m/z 推断 —— 质量大的话结果很不靠谱。")

    def _set_blank(self, path: str, readable: str = ""):
        self.blank_path = path
        self.blank_readable = readable or path
        _show_name(self.blank_label, path, self.blank_readable,
                   "未选（不做空白比对）")
        self.blank_clear.show()

    def _on_clear_blank(self):
        self.blank_path = ""
        self.blank_readable = ""
        self.blank_label.setText("未选（不做空白比对）")
        self.blank_label.setToolTip("")
        self.blank_clear.hide()
        self._set_status("已清除空白。污染诊断退回纯形状推断。")

    def _warm_index(self, path):
        if self.warmer and self.warmer.isRunning():
            return
        self._set_status(f"正在读取文件索引…（首次需几秒）")
        self.warmer = IndexWarmer(path)
        self.warmer.ready.connect(self._on_index_ready)
        self.warmer.failed.connect(
            lambda e: self._set_status(f"文件读取失败：{e}")
        )
        self.warmer.start()

    def _on_index_ready(self, n):
        self._set_status(f"文件已就绪（{n} 张 MS1 谱已载入）。输入 m/z 后按回车。")

    def _on_analyze(self):
        if self.worker and self.worker.isRunning():
            return
        raw = self.mz_edit.text().strip()
        if not raw:
            self._set_status("先输入一个 m/z。")
            self.mz_edit.setFocus()
            return
        try:
            mz = float(raw)
        except ValueError:
            self._set_status(f"m/z 只能填数字，收到的是「{raw}」")
            self.mz_edit.setFocus()
            return
        if not (30 <= mz <= 3000):
            self._set_status(f"m/z {mz} 超出合理范围（30–3000），请确认。")
            return

        pol = "POS" if self.rb_pos.isChecked() else "NEG"
        adduct = self.adduct_box.currentText()
        ppm = float(self.ppm_box.currentText())

        self.go_btn.setEnabled(False)
        self.go_btn.setText("分析中…")
        self._set_status(
            f"正在分析 m/z {mz:.4f}（{pol}，{adduct}）…"
            + ("首次分析需要建立碎片索引，可能十几秒。" if self.file_path else "")
        )

        self.worker = AnalyzeWorker(mz, self.readable_path or self.file_path,
                                    pol, adduct, ppm,
                                    blank_path=self.blank_readable or self.blank_path)
        self.worker.done.connect(self._on_result)
        self.worker.failed.connect(self._on_failed)
        # 污染诊断阶段的状态提示（2026-12-24）
        self.worker.stage.connect(self._set_status)
        self.worker.start()

    def _on_failed(self, tb):
        self.go_btn.setEnabled(True)
        self.go_btn.setText("分析")
        self._set_status("分析出错，详见「完整报告」。")
        self.raw_out.setPlainText(tb)

    def _on_copy(self):
        if not self.result:
            return
        QApplication.clipboard().setText(solver.format_result(self.result))
        self._set_status("完整报告已复制到剪贴板。")

    @staticmethod
    def _compound_tip(names):
        """第 7 列 tooltip：完整候选列表 + 数据来源 + 排序依据 + 免责。

        2026-12-23 抽成独立方法，因为「类别」和「无类别」两条分支
        要共用同一段说明，写两遍必然改漏一处。
        """
        meta = compound_name.meta()
        tip = ["同一分子式的候选化合物（越靠前越常见）：", ""]
        for i, n in enumerate(names, 1):
            show = compound_name.display_name(n)
            line = f"{i}. {show}"
            # 脂质双名：显示缩写，同时把 IUPAC 名缩进附在下一行，
            # 免得用户以为我们只认识缩写、不知道具体结构
            if show != n["name"]:
                line += f"\n      （{n['name']}）"
            if n.get("class"):
                line += f"　[{n['class']}]"
            if n.get("kegg"):
                line += f"　{n['kegg']}"
            if n.get("src") == "LM":
                line += "　LIPID MAPS"
            tip.append(line)
        # 数据来源与许可（必填，CC BY 4.0 的署名义务）
        # ⚠️ 这里写的是「本库由哪些数据源构成」，不是「当前这条来自哪里」。
        #    所以亮氨酸的 tooltip 里也会出现 LIPID MAPS —— 那是对的，
        #    因为库确实拼接了它。单个条目来自哪个库，看条目末尾的
        #    `LIPID MAPS` 标记（只有脂质条目才有）。
        tip += ["", "数据来源与许可："]
        tip.append(f"  · {meta.get('_source', 'ChEBI')}")
        tip.append(f"      {meta.get('_license', 'CC BY 4.0')}")
        if meta.get("_source_lipid"):
            tip.append(f"  · {meta['_source_lipid']}（脂类条目）")
            tip.append(f"      {meta.get('_license_lipid', 'CC BY 4.0')}")
        tip.append(f"库规模：{meta.get('n_formula', 0)} 个分子式")
        tip += ["",
                "排序依据：",
                "  通用代谢物 ① 名字是否像俗名（不是 IUPAC 系统名）",
                "            ② 是否被 KEGG 收录（= 真实生物分子）",
                "            ③ KEGG 编号（越小越基础）",
                "            ④ EBI 校对星级",
                "  脂质类     ① 头部基团常见度（PC/PE/TG/ST 优先）",
                "            ② 氧化修饰少的优先",
                "            ③ 总碳数在 30~52（哺乳动物主峰区间）优先",
                "",
                "⚠ 这些只是「质量相同的常见物质」，",
                "MS1 和 MS2 都无法区分同分异构体，需要标准品比对。",
                "脂质的 sn 位置异构（PC 16:0/18:1 vs PC 18:0/16:1）",
                "在质量上完全相同，只能靠 MS3 或标准品区分。"]
        return "\n".join(tip)

    @staticmethod
    def _set_col_aligns(tb, aligns):
        """给表格逐列统一「表头」和「单元格」的对齐方式。

        🚨 这才是表头/内容对不齐的真正原因（2026-12-23 泰哥第二次反馈）
        ------------------------------------------------------------------
        **QTableWidget 的表头默认是居中对齐**（Qt 的默认行为），
        而单元格文本默认是左对齐。所以只要不给某一列显式设表头对齐，
        这一列就是「表头在正中、内容在左边」—— 5 列里 3 列这样，
        整张表看着就是错落的，怎么调列宽都没用。

        第一次修的时候我只给「质量偏差 / 置信度 / 碎片吻合」和
        「# / RDBE」设了，**忘了名称、中文名、类别、其他名称、来源这 5 列**，
        它们全走默认居中 —— 截图里就是这个样子。

        现在改成：**每一列都必须显式指定**，一个不漏。
        aligns 是长度等于列数的列表，每项是 Qt.Align* 组合。

        同时设两头（表头 + 单元格），保证同一列里的文字是同一条基准线：
          - 文字列（名称/中文名/类别）→ 左对齐，最自然
          - 数字列（ppm/强度/置信度）→ 右对齐，小数点对齐才好比大小
          - 编号/标记列（#/RDBE/M）→ 居中，短且对称
        """
        for col, al in enumerate(aligns):
            hi = tb.horizontalHeaderItem(col)
            if hi is not None:
                hi.setTextAlignment(al)
        # 单元格对齐在填数据时逐格设（因为有些格要特殊处理颜色），
        # 这里只把「默认对齐」记在表上，填表函数统一读它。
        tb._col_aligns = aligns

    @staticmethod
    def _apply_col_aligns(tb):
        """按 `_col_aligns` 把表里所有已填充的格子统一对齐。

        为什么不在填表时逐格设：漏写一处就是那一列歪掉，而且很难发现。
        填完一次性覆盖，保证「表头对齐 == 内容对齐」这个不变量。
        """
        aligns = getattr(tb, "_col_aligns", None)
        if not aligns:
            return
        for r in range(tb.rowCount()):
            for c, al in enumerate(aligns):
                it = tb.item(r, c)
                if it is not None and c < len(aligns):
                    it.setTextAlignment(al)

    @staticmethod
    def _style_small_table(tb, widths, aligns=None):
        """给「同位素」Tab 里的小表统一外观。

        这些小表行数很少（同位素最多 M~M+4 五行），所以：
        - 不给滚动条、不显示竖表头，高度正好放下内容
        - 列宽全部**定死**，并把表格总宽也定死 → 表格靠左，右侧留白

        🚨 最后一列不能用 Stretch（2026-12-23 实测）
        ------------------------------------------
        第一版让最后一列 Stretch「吃掉剩余宽度」，结果「ppm 偏差」这一列
        被拉到 382px、理论表的「实测/理论」被拉到 602px —— 数字右对齐，
        于是数字跑到表格最右边，和前面的列隔着几十个字符的空白，
        看起来像两截断开的表。**表格该按内容宽，不该撑满容器。**

        aligns（可选）：逐列对齐方式。不传时默认「首列居中、其余右对齐」，
        这是给全数字小表用的。RDBE 的剔除表第 3 列是长句话，
        右对齐会读得很别扭，所以它传自己的 aligns。
        """
        tb.verticalHeader().setVisible(False)
        tb.setEditTriggers(QAbstractItemView.NoEditTriggers)
        tb.setSelectionMode(QAbstractItemView.NoSelection)
        tb.setShowGrid(False)
        tb.setAlternatingRowColors(True)
        tb.setFocusPolicy(Qt.NoFocus)
        tb.verticalHeader().setDefaultSectionSize(24)
        tb.setVerticalScrollBarPolicy(Qt.ScrollBarAlwaysOff)
        tb.setHorizontalScrollBarPolicy(Qt.ScrollBarAlwaysOff)
        hh = tb.horizontalHeader()
        hh.setHighlightSections(False)
        total = 0
        for i, w in enumerate(widths):
            hh.setSectionResizeMode(i, QHeaderView.Fixed)
            tb.setColumnWidth(i, w)
            total += w
        # 把表的总宽锁死，右边自然留白 —— 不再靠 Stretch 撑满
        tb.setMaximumWidth(total + 2 * tb.frameWidth() + 2)
        # 表头 + 单元格对齐走同一套（标记居中、数字右对齐）
        if aligns is None:
            aligns = [Qt.AlignCenter] + [Qt.AlignRight | Qt.AlignVCenter] * (len(widths) - 1)
        MainWindow._set_col_aligns(tb, aligns)

    def _fit_small_table(self, tb):
        """把小表高度压到正好放下所有行，避免它吃掉下面一堆空白。

        ⚠️ 表头在 widget 还没 show 时 height() 返回 0（还没做布局），
        所以这里取 max(实际, 28) 兜底，否则首次填表会少算一整行表头，
        最后一行的文字被切掉一半。
        """
        n = tb.rowCount()
        head_h = max(tb.horizontalHeader().height(), 28)
        h = head_h
        h += tb.verticalHeader().defaultSectionSize() * max(n, 1)
        h += 2 * tb.frameWidth() + 2
        tb.setFixedHeight(h)

    def _fit_comp_table(self, n_rows):
        """让下方化合物表正好放下 n 行，剩下的高度全给主表。

        🚨 为什么要算（2026-12-23，布局试了四版）
        --------------------------------------
        QTableWidget 的 sizeHint 是常量、与行数无关。所以「按内容自动变高」
        必须自己算：表头高 + n 行 × 行高 + 边框。

        但**只设 comp_table 的高度不够** —— splitter 会按自己的比例分配。
        所以这里同时调 splitter.setSizes()，把「下方表需要的高度」和
        「剩下的全给主表」写死。这是唯一在四个方案里稳定的做法。

        ⚠️ setSizes 在 widget 还没显示时调用会被布局覆盖，
           所以窗口 show 之前那次调用是「尽力而为」，show 之后
           （_on_result 时）那次才真正生效。
        """
        h = self.comp_table.horizontalHeader().height()
        h += self.comp_table.verticalHeader().defaultSectionSize() * max(n_rows, 1)
        h += 2 * self.comp_table.frameWidth() + 6
        self.comp_table.setFixedHeight(h)
        # 给标题行留 32px（"可能的化合物 · C9H11NO3 · 共 5 个" 那一行）
        want_bottom = h + 32
        sp = getattr(self, "_cand_split", None)
        if sp is not None and sp.height() > want_bottom + 120:
            sp.setSizes([sp.height() - want_bottom, want_bottom])

    def _on_candidate_selected(self):
        if self._filling_table or not self.result:
            return
        rows = self.table.selectionModel().selectedRows()
        if not rows:
            return
        idx = rows[0].row()
        cands = self.result.get("candidates") or []
        if 0 <= idx < len(cands):
            self._render_isotope_for(cands[idx])
            self._render_ms2_for(cands[idx])
            self._render_compounds_for(cands[idx])
            # RDBE 页只有第 ③ 块跟行（前两块是全局的，见 _render_rdbe）
            self._render_rdbe_break(cands[idx])

    def _render_compounds_for(self, cand):
        """把「这个分子式对应的全部候选化合物」列在下面的表里。

        🚨 为什么要有这张表（2026-12-23 泰哥指出）
        ---------------------------------------
        主表第 7 列只能写 `【氨基酸】 L-tyrosine 等 5 个` —— 460px 只放得下
        第一个名字，剩下 4 个藏在 tooltip 里。等于「说有 5 个，只给你看 1 个」。
        现在全部摊开成表，一眼看完。

        列的含义：
          名称     —— 显示名（脂质优先显示 `PC 34:1` 这类缩写）
          类别     —— 化合物类别，脂质会标出具体子类
          其他名称 —— 同一物质的另一种写法（脂质的 IUPAC 名、
                      编码式原形）。没有就留空。
          来源     —— ChEBI / LIPID MAPS，即这条记录由哪个库给出

        ⚠️ 表里必须说清「这些只是同分子式的可能性，MS1 分不开」——
           所以标题上写了「同一分子式，质量完全相同」。
        """
        formula = cand.get("formula") or ""
        names = compound_name.lookup(formula, limit=5)
        self.comp_table.setRowCount(0)

        if not names:
            self.comp_title.setText(f"可能的化合物　·　{formula}　（库里未收录这个分子式）")
            self.comp_table.setRowCount(1)
            it = QTableWidgetItem("—")
            it.setForeground(QColor(MUTED))
            self.comp_table.setItem(0, 0, it)
            it1 = QTableWidgetItem(
                "不在我们收录的分子式里。不代表它不存在 —— "
                "可能是冷门天然产物、药物、或非生物来源的化合物。")
            it1.setForeground(QColor(MUTED))
            self.comp_table.setItem(0, 1, it1)
            for c in range(2, 6):
                self.comp_table.setItem(0, c, QTableWidgetItem(""))
            self.comp_table.setSpan(0, 1, 1, 5)
            self._fit_comp_table(1)
            return

        cls_list = compound_name.classes_of(formula)
        n_lm = sum(1 for n in names if n.get("src") == "LM")
        n_zh = sum(1 for n in names if compound_name.zh_name(n))
        head = f"可能的化合物　·　{formula}　·　共 {len(names)} 个"
        if cls_list:
            head += "　·　" + "、".join(cls_list[:3])
        if n_lm:
            head += f"　·　其中 {n_lm} 个来自 LIPID MAPS"
        # 有多少个有中文名，标题上说明 —— 否则用户看到一片「—」会以为坏了
        if n_zh:
            head += f"　·　{n_zh}/{len(names)} 个有中文名"
        self.comp_title.setText(head)
        # 完整的一句放在 tooltip：标题栏本来就窄，塞太多会挤掉重要信息。
        # 鼠标停一下能看到「中文名是哪来的、为什么有的没有」。
        self.comp_title.setToolTip(
            f"中文名来源：人工核对 {len(compound_name._load_zh())} 条核心代谢物"
            f"（KEGG C00001–C00999 覆盖 92%），"
            f"其余为 Wikidata 社区标签（CC0）。\n"
            f"没有中文名的保持英文名 —— 不做机器翻译，"
            f"因为翻出来的名字在任何中文文献里都查不到，反而误导。")

        self.comp_table.setRowCount(len(names))
        mono = QFont(FONT_MONO, 9)
        for i, n in enumerate(names):
            show = compound_name.display_name(n)
            raw = n.get("name") or ""
            alias = n.get("alias") or ""
            zh = compound_name.zh_name(n)

            it0 = QTableWidgetItem(str(i + 1))
            it0.setTextAlignment(Qt.AlignCenter)
            it0.setForeground(QColor(MUTED))
            self.comp_table.setItem(i, 0, it0)

            # 名称：脂质缩写用等宽字体，一眼和数据区分
            it1 = QTableWidgetItem(show)
            it1.setForeground(QColor(TEXT))
            if n.get("src") == "LM" or show != raw:
                it1.setFont(mono)
            self.comp_table.setItem(i, 1, it1)

            # ── 中文名 ──
            # 没有就写「—」并说明原因，**不留空**。
            # 空单元格看起来像「还没加载完」，一个「—」才明确是「没有」。
            if zh:
                it_zh = QTableWidgetItem(zh)
                it_zh.setForeground(QColor(TEXT))
                # 出处要分开说：人工核对过的可以直接信，
                # Wikidata 社区标签繁简混杂、偶有张冠李戴，
                # 两者可信度不是一回事，用户有权知道。
                org = compound_name.zh_origin(n)
                if org == "manual":
                    it_zh.setToolTip(
                        f"{zh}\n\n人工核对（本项目）——核心代谢物逐个校对过。")
                    it_zh.setForeground(QColor(TEXT))
                elif org == "fallback":
                    it_zh.setToolTip(
                        f"{zh}\n\n按 ChEBI 本体沿父类上溯得到，"
                        f"仅在该父类与化合物为同一物质时才会补上。")
                    it_zh.setForeground(QColor("#64748b"))
                else:
                    it_zh.setToolTip(
                        f"{zh}\n\n来自 Wikidata（CC0）。\n"
                        f"中文名由社区维护，与英文名并非严格一一对应，"
                        f"仅作辅助理解，检索请用英文名。")
                    it_zh.setForeground(QColor("#475569"))
            else:
                it_zh = QTableWidgetItem("—")
                it_zh.setForeground(QColor("#cbd5e1"))
                if n.get("src") == "LM":
                    it_zh.setToolTip(
                        "脂质条目来自 LIPID MAPS，没有 ChEBI 编号，"
                        "所以查不到中文名。\n"
                        "脂质的国际通用写法就是 `PC 34:1` 这种缩写，"
                        "不需要中文。")
                else:
                    it_zh.setToolTip(
                        "这个化合物既不在人工核对表里，"
                        "Wikidata 上也没有中文标签。\n\n"
                        "核心代谢物（KEGG C00001–C00999）我们人工核对了 92%，"
                        "再往后的条目覆盖率就低了 ——\n"
                        "我们不做机器翻译，因为翻出来的名字在任何中文文献里"
                        "都查不到，反而误导。")
            self.comp_table.setItem(i, 2, it_zh)

            it2 = QTableWidgetItem(n.get("class") or "—")
            it2.setForeground(QColor(TEXT if n.get("class") else MUTED))
            self.comp_table.setItem(i, 3, it2)

            # 其他名称：显示名之外的那个写法
            other = raw if show != raw else (alias if alias and alias != show else "")
            it3 = QTableWidgetItem(other or "—")
            it3.setForeground(QColor(MUTED))
            if other:
                it3.setToolTip(other)
            self.comp_table.setItem(i, 4, it3)

            src = "LIPID MAPS" if n.get("src") == "LM" else "ChEBI"
            it4 = QTableWidgetItem(src)
            it4.setForeground(QColor(C_HIGH if n.get("src") == "LM" else MUTED))
            # 精确编号放 tooltip：ChEBI ID / KEGG 编号都是溯源用的
            ids = []
            if n.get("id"):
                ids.append(f"ChEBI:{n['id']}")
            if n.get("kegg"):
                ids.append(f"KEGG:{n['kegg']}")
            if n.get("stars"):
                ids.append(f"EBI 星级:{n['stars']}")
            if zh:
                org = compound_name.zh_origin(n)
                tag = {"manual": "人工核对", "wikidata": "Wikidata(CC0)",
                       "fallback": "ChEBI 父类回退"}.get(org, "Wikidata(CC0)")
                ids.append(f"中文名: {tag}")
            if ids:
                it4.setToolTip("　".join(ids))
            self.comp_table.setItem(i, 5, it4)

        # 填完统一刷对齐（同主表）—— 保证表头与内容同一条基准线
        self._apply_col_aligns(self.comp_table)

        # 选中行 → 上面对应行（方便对照 ppm / RDBE）
        self._fit_comp_table(len(names))
        self._sync_comp_selection()

    def _sync_comp_selection(self):
        """化合物表默认选中第 1 行 —— 它就是「最可能的那个」。"""
        if self.comp_table.rowCount() > 0:
            self.comp_table.selectRow(0)

    # ---------------- RDBE 页 ----------------
    def _render_rdbe(self, res):
        """整页渲染 RDBE Tab。三块：剔除账本 / 脂质解码 / Top1 拆解。

        🚨 为什么这一页不跟候选行走（2026-12-23 泰哥定案）
        ----------------------------------------------
        这个 Tab 和同位素、二级谱不一样：那两页的内容是「某个分子式的」，
        换一行就该换内容。而这里前两块是**全局**的：

          ① 剔除账本 —— 整轮枚举扔掉了 N 个式子，跟选中哪一行无关。
             跟行走的话，点第 3 名会看到一个只有一行的账本（甚至空），
             用户会以为「RDBE 这次没剔东西」。
          ② 脂质解码 —— 覆盖**所有**候选。因为 RDBE 分不出正确答案
             （实测 PC 34:1 和 C38H81N9S3 的 RDBE 都是 3.0），
             那它对每个候选都得给出「如果成立，链双键数是几」，
             让用户自己拿去和 MS2/标准品比对。

        只有第 ③ 块（拆解）是跟 Top1 走的，而且这里固定显示 Top1，
        不跟随选中行 —— 标题里就写着「Top1 的」。
        """
        pruned = res.get("rdbe_pruned") or {}
        decode = res.get("lipid_decode") or []
        cands = res.get("candidates") or []

        n_rdbe = pruned.get("rdbe_total", 0)
        n_other = pruned.get("other_total", 0)

        # ── 页面说明 ──
        # 一句话交代定位，避免用户把它当「第四个独立证据」。
        self.rdbe_intro.setText(
            "这一页只做两件事：① 用 RDBE 把物理上不成立的分子式剔掉；"
            "② 在能识别骨架时（磷脂、甘油酯、脂肪酸）反推链上双键数。"
            "RDBE 是从分子式算出来的，不是独立测量 —— "
            "它不能用来给候选排序（同质量的异构分子式 RDBE 常常完全相同）。"
        )
        fit_wrapped(self.rdbe_intro)

        # ── ① 剔除账本 ──
        self._fill_prune_table(pruned, res.get("n_candidates_total", 0))

        # ── ② 脂质解码 ──
        self._fill_lipid_table(decode)

        # ── ③ 拆解：默认给 Top1，用户点哪行就换哪行 ──
        if cands:
            self._render_rdbe_break(cands[0])
        else:
            self.rdbe_break_lbl.setText("③ 不饱和度拆解")
            self.rdbe_detail.setPlainText("还没有结果。")

    def _render_rdbe_break(self, cand):
        """渲染第 ③ 块「某条候选的不饱和度拆解」。

        🚨 为什么这块要跟选中行走（2026-12-23 实测发现）
        --------------------------------------------
        前两块（剔除账本、脂质解码）是全局的，跟行走没意义。
        但这一块不一样 —— 实测 m/z 760.5851 时 Top1 是 `C38H81N9S3`
        （反正不是 PC），真正想要的 `PC 34:1` 排在第 2。
        如果这条只钉死 Top1，用户点开第 2 名想看它的拆解就没地方看。

        主表的 RDBE 列 tooltip 只能放 6 种拆分，完整的（环上界、
        苯环条件推理、能直接排除什么）只有这里放得下。
        所以：**点哪行给哪行**。
        """
        comp = cand.get("comp") or {}
        f = cand.get("formula") or "?"
        self.rdbe_break_lbl.setText(f"③ {f} 的不饱和度拆解")
        if not comp:
            self.rdbe_detail.setPlainText("这条候选没有可用元素组成。")
            return
        try:
            txt = "\n".join(solver.rdbe_section_lines(cand))
        except Exception as e:  # 单条数据坏了不该让整页空白
            txt = f"（这一条解析失败：{e}）"
        # 报告函数开头留了一个空行（给 format_result 拼接用），去掉
        self.rdbe_detail.setPlainText(txt.lstrip("\n"))

    def _fill_prune_table(self, pruned, n_total):
        """填「剔除了哪些不合理的分子式」表。

        🚨 两组必须分开说，不能加在一起报总数（2026-12-23）
        ----------------------------------------------
        RDBE 只负责其中三条（负数、非整数、超碳骨架）。氢碳比、氮规则
        那些跟 RDBE 毫无关系。如果标题写「剔除了 722 个」，
        用户就会以为 RDBE 剔了 722 个 —— 其中 8 个其实是别的规则的功劳。
        所以标题里把两组数字摊开，表里也只列 RDBE 那几条，
        其他规则用一句灰字带过。
        """
        items = pruned.get("rdbe_items") or []
        others = pruned.get("other_items") or []
        n_rdbe = pruned.get("rdbe_total", 0)
        n_other = pruned.get("other_total", 0)

        if n_rdbe == 0 and n_other == 0:
            # 「一个都没剔」有两种情况，必须分清 ——
            # ① 真的全都合法（候选很少，比如 C9H11NO3 那条路走的小质量）
            # ② 枚举根本没跑起来（m/z 离谱、加合物选错）
            # 都写「全部通过」会误导第二种情况。
            if n_total:
                self.rdbe_prune_note.setText(
                    "这次枚举没有分子式被剔除 —— "
                    "落在质量窗口内的组合全部通过了化学规则检查。")
            else:
                self.rdbe_prune_note.setText(
                    "这次没有可用的候选式（没找到任何符合质量的元素组合），"
                    "所以 RDBE 没有东西可剔。先检查 m/z 和加合物假设对不对。")
            self.rdbe_prune_table.setRowCount(0)
            self._fit_small_table(self.rdbe_prune_table)
            self.rdbe_prune_note.setToolTip("")
            return

        # ⚠️ 「候选全被剔光」和「根本没找到质量匹配」要说不同的话
        # （2026-12-23 实测：两种都会让 candidates 为空，但原因完全不一样）
        if not n_total:
            if pruned.get("grand_total"):
                note = (f"所有落在质量窗口内的组合都被剔掉了 —— "
                        f"其中 RDBE 剔 {n_rdbe} 个，其他规则剔 {n_other} 个。\n"
                        f"这种情况下更可能是加合物选错了、或这个峰不是单分子离子"
                        f"（源内碎裂/多聚体），而不是真的有这么个分子。")
            else:
                note = ("这个质量窗口里没有任何元素组合，"
                        "所以 RDBE 没有东西可剔。先检查 m/z 和加合物假设。")
            self.rdbe_prune_note.setText(note)
            fit_wrapped(self.rdbe_prune_note)
            self.rdbe_prune_table.setRowCount(0)
            self._fit_small_table(self.rdbe_prune_table)
            return

        note = (f"RDBE 剔掉 {n_rdbe} 个，其他化学规则剔掉 {n_other} 个。"
                f"下表只列 RDBE 负责的那几条 —— 别的规则不算它的功劳。")
        if others:
            names = "、".join(f"{o['reason']} {o['count']} 个" for o in others)
            note += (f"\n其他规则剔掉的：{names}。"
                    f"这些判据跟不饱和度无关，所以不列进下表。")
        self.rdbe_prune_note.setText(note)
        fit_wrapped(self.rdbe_prune_note)

        self.rdbe_prune_table.setRowCount(len(items))
        mono = QFont(FONT_MONO, 9)
        for r, it in enumerate(items):
            it0 = QTableWidgetItem(it["reason"])
            it0.setForeground(QColor(TEXT))
            self.rdbe_prune_table.setItem(r, 0, it0)

            it1 = QTableWidgetItem(str(it["count"]))
            it1.setFont(mono)
            it1.setForeground(QColor(C_LOW) if it["count"] else QColor(MUTED))
            self.rdbe_prune_table.setItem(r, 1, it1)

            it2 = QTableWidgetItem(it.get("why") or "")
            it2.setForeground(QColor(MUTED))
            self.rdbe_prune_table.setItem(r, 2, it2)
        self._apply_col_aligns(self.rdbe_prune_table)
        self._fit_small_table(self.rdbe_prune_table)

        # 账本比通过数还多的情形要解释一句 —— 否则用户会怀疑「剔得比留下的多」
        if n_total and (n_rdbe + n_other) > n_total * 3:
            self.rdbe_prune_note.setToolTip(
                "剔除数比最终候选数多得多是正常的：\n"
                "枚举时是「元素组合的笛卡尔积」，在收敛到质量窗口前后"
                "会先试出大量组合，RDBE 在这些组合上就先把明显不成立的扔掉，\n"
                "所以它的计数本来就远大于最后留下的候选数。"
                "这不是「筛掉了很多合理答案」。")
        else:
            self.rdbe_prune_note.setToolTip("")

    def _fill_lipid_table(self, decode):
        """填「脂质双键数解码」表。

        🚨 同一分子式出现多行是正常的（2026-12-23 实测）
        --------------------------------------------
        `C42H82NO8P` 在库里同时是 `PC 34:1` 和 `PE 37:1` —— 这是同分异构，
        不是数据错误：42 个碳 82 个氢，按 PC 头基算是 34:1，按 PE 头基
        算就是 37:1（PE 头基小，剩下的碳都归链）。
        所以一个分子式可能给两行解码结果，用户自己按 MS2 判断哪个头基对。

        验算不通过的行标橙 —— 那不是我们算错，就是库里那条标注有问题
        （实测 LMSD 里 `C7H12NO8P` 被标成 `PE 37:0`，7 个碳撑不起 37 碳链）。
        """
        rows = []
        for entry in decode:
            for d in (entry.get("decodes") or []):
                rows.append((entry.get("rank"), entry.get("formula"), d))

        if not rows:
            self.rdbe_lipid_note.setText(
                "这次候选里没有能识别出固定骨架的脂质。\n"
                "脂质解码需要库里有对应条目（LIPID MAPS 收录的磷脂/甘油酯/脂肪酸），"
                "非脂质分子式没有可减的「骨架固定当量」，套不出双键数。")
            fit_wrapped(self.rdbe_lipid_note)
            self.rdbe_lipid_table.setRowCount(0)
            self._fit_small_table(self.rdbe_lipid_table)
            return

        n_ok = sum(1 for _, _, d in rows if d.get("match"))
        n_bad = len(rows) - n_ok
        note = (f"{len(rows)} 条可解码，其中 {n_ok} 条与库里标注的双键数一致。"
                f"算法：链双键数 = RDBE − 骨架固定占用的当量数。")
        if n_bad:
            note += f"\n有 {n_bad} 条对不上（标橙）—— 优先怀疑库里那条标注有问题。"
        note += "\n想看某个分子式的完整拆解，回「候选式」页点那一行。"
        self.rdbe_lipid_note.setText(note)
        fit_wrapped(self.rdbe_lipid_note)
        self.rdbe_lipid_note.setToolTip(
            "骨架固定当量：PC/PE/PG/PA/PA/DG 占 2（甘油 + 2 个酯键）；\n"
            "PI 占 3（多一个肌醇六元环）、PS 占 3（多一个丝氨酸羧基）；\n"
            "TG 占 3；MG、游离脂肪酸占 1。\n"
            "`O-` 前缀是醚键（plasmanyl，无羰基），固定当量再减 1；\n"
            "`P-` 前缀是乙烯基醚（plasmenyl），那个 C=C 本来就该算进链双键，不增不减。\n\n"
            "这套系数在库内 1669 条脂质上回测，1662 条一致 = 99.6%。")

        self.rdbe_lipid_table.setRowCount(len(rows))
        mono = QFont(FONT_MONO, 9)
        prev_formula = None
        for r, (rank, formula, d) in enumerate(rows):
            ok = bool(d.get("match"))

            # 名次：同一个分子式的第二条解码留空（2026-12-23 实测优化）
            # 实测 C42H82NO8P 会出两行（PC 34:1 / PE 37:1），两个「2」
            # 并排看着像重复行。第二行留空 + 画一道分隔，读起来是
            # 「同一个式子的两种头基解释」。
            if formula == prev_formula:
                it0 = QTableWidgetItem("〃")
                it0.setForeground(QColor("#cbd5e1"))
                it0.setToolTip("同一分子式的另一种头基解释（同分异构）")
            else:
                it0 = QTableWidgetItem(str(rank) if rank else "—")
                it0.setForeground(QColor(MUTED))
            prev_formula = formula
            self.rdbe_lipid_table.setItem(r, 0, it0)

            it1 = QTableWidgetItem(formula or "—")
            it1.setFont(mono)
            it1.setForeground(QColor(TEXT))
            self.rdbe_lipid_table.setItem(r, 1, it1)

            # 识别为：`PC 34:1` + 头基中文名放 tooltip
            alias = d.get("alias") or ""
            it2 = QTableWidgetItem(alias or d.get("headgroup") or "—")
            it2.setFont(mono)
            it2.setForeground(QColor(TEXT if ok else C_MED))
            it2.setToolTip(
                f"{d.get('headgroup_cn') or ''}　"
                f"骨架固定占用 {d.get('fixed_equivalents')} 个当量\n"
                f"（{d.get('fixed_note') or ''}）\n\n"
                f"链长按标注 {d.get('chain_carbon')} 碳。")
            self.rdbe_lipid_table.setItem(r, 2, it2)

            it3 = QTableWidgetItem(f"{d.get('rdbe')}")
            it3.setFont(mono)
            it3.setForeground(QColor(TEXT))
            self.rdbe_lipid_table.setItem(r, 3, it3)

            it4 = QTableWidgetItem(f"−{d.get('fixed_equivalents')}")
            it4.setFont(mono)
            it4.setForeground(QColor(MUTED))
            self.rdbe_lipid_table.setItem(r, 4, it4)

            # 链双键数：一致就写数字，不一致写「算出 vs 标注」
            if ok:
                it5 = QTableWidgetItem(f"{d.get('chain_dbe')}")
                it5.setForeground(QColor(C_HIGH))
                it5.setToolTip(
                    f"✓ RDBE 验算通过：{d.get('rdbe')} − "
                    f"{d.get('fixed_equivalents')} = {d.get('chain_dbe')}，"
                    f"与库标注一致。\n这个双键数可以直接用。")
            else:
                it5 = QTableWidgetItem(
                    f"{d.get('chain_dbe')} ≠ {d.get('lib_dbe')}")
                it5.setForeground(QColor(C_MED))
                it5.setToolTip(
                    f"⚠ 与库标注不符：RDBE {d.get('rdbe')} − "
                    f"{d.get('fixed_equivalents')} = {d.get('chain_dbe')}，"
                    f"但库里标的是 {d.get('lib_dbe')}。\n"
                    f"先怀疑库里那条标注有问题（LIPID MAPS 有已知脏数据），"
                    f"但也可能是头基判断错了 —— 换个头基再算一次。")
            it5.setFont(mono)
            self.rdbe_lipid_table.setItem(r, 5, it5)

        self._apply_col_aligns(self.rdbe_lipid_table)
        self._fit_small_table(self.rdbe_lipid_table)

    def _clear_rdbe(self):
        """清空 RDBE 页（错误/空态时调用）。

        ⚠️ 必须清 —— 不清的话上一次的账本会留在页面上，
           用户会以为这次的枚举也剔了 714 个。

        ⚠️ intro 文案不清空（2026-12-23 实测发现）
        -------------------------------------
        第一版连 intro 一起清，结果 m/z 超出范围（比如填 99999）时
        整页只剩一个空标题 —— 那时候用户最需要知道的就是
        「这一页本该显示什么、为什么现在没有」。
        所以 intro 保留，只在表格区域说明「这次没剔」。
        """
        self.rdbe_prune_note.setText("")
        self.rdbe_prune_table.setRowCount(0)
        self._fit_small_table(self.rdbe_prune_table)
        self.rdbe_lipid_note.setText("还没有候选式，未做脂质解码。")
        self.rdbe_lipid_table.setRowCount(0)
        self._fit_small_table(self.rdbe_lipid_table)
        self.rdbe_break_lbl.setText("③ 不饱和度拆解")
        self.rdbe_detail.setPlainText("还没有分析结果。")

    # ---------------- 渲染 ----------------
    def _on_result(self, res):
        self.go_btn.setEnabled(True)
        self.go_btn.setText("分析")
        self.result = res

        if res.get("error") and not res.get("candidates"):
            self._set_status(f"没结果：{res['error']}")
            # 污染卡片要收起来：上一次分析的结论不能留在这次的空结果上
            self.pollute_card.hide()
            # 同样要清掉空态的灰色内联样式
            self.top_formula.setStyleSheet("")
            self.top_formula.setText("—")
            self.top_conf.setText("")
            self.rel_badge.setText("无结果")
            self.rel_badge.setStyleSheet(
                f"background:{C_LOW_BG}; color:{C_LOW}; border-radius:9px;"
                f" padding:3px 14px; font-weight:700; font-size:8.5pt;"
            )
            self.rel_note.setText(res["error"])
            fit_wrapped(self.rel_note)
            self.score_board.set_grade(None)
            self._clear_evidence()
            # ⚠️ 三张表全要清（2026-12-23 冒烟测出来的）
            # ----------------------------------------------------
            # 不清的话，上一次分析的候选会留在表里 ——
            # 用户会以为这次的结果里也有那些分子式/化合物。
            #
            # 冒烟实测第一次只清了化合物表，主表还留着上一次的 1 行
            # （C16H32O2），所以这次把主表、同位素 Tab、二级谱 Tab 一起清。
            self._filling_table = True
            self.table.setRowCount(0)
            self._filling_table = False
            self.iso_title.setText("同位素实测 vs 理论")
            self.iso_bar.set_data({}, {})
            # 清空改成表格后的三个控件（2026-12-23）
            self.iso_obs_table.setRowCount(0)
            self.iso_theo_table.setRowCount(0)
            self.iso_obs_note.setText("还没有分析结果。")
            self.iso_verdict.setText("")
            self.ms2_title.setText("二级谱碎片")
            self.ms2_table.setRowCount(0)
            self.ms2_plot.set_data([], {}, None)
            self.comp_title.setText("可能的化合物")
            self.comp_table.setRowCount(0)
            self._fit_comp_table(1)
            # RDBE 页也要清 + 仍要把账本显示出来（2026-12-23）
            # 「一个候选都没剩」恰恰是最该看剔除账本的时候 ——
            # 用户会问「为什么一个都没有」，答案就在那张表里。
            self._clear_rdbe()
            if res.get("rdbe_pruned"):
                self._fill_prune_table(res["rdbe_pruned"], 0)
            self.raw_out.setPlainText(solver.format_result(res))
            self._render_warnings(res.get("warnings") or [])
            return

        self._render_conclusion(res)
        # 🚨 污染诊断紧跟结论（2026-12-24）：如果这个峰根本是脏东西，
        # 后面那些分子式/同位素/碎片全都白算，必须先让人看见。
        self._render_pollution(res)
        # 候选式页的提示文字要跟着判定改口径（2026-12-24 看截图发现）
        # 判定是污染时，表格里那行「phthalic anhydride」会被读成答案，
        # 得在表格上方先说清这是假设性结论。
        _pv = (res.get("_pollution") or {}).get("verdict")
        _pinfo = res.get("_pollution") or {}
        _podd = bool(_pinfo.get("too_wide") or _pinfo.get("gradient_like")
                     or _pinfo.get("full_rt"))
        _pfull = bool(_pinfo.get("full_rt"))
        if _pv == "pollute":
            self.cand_hint.setText(
                "⚠ 干扰诊断认为这个峰可能是背景污染。下面这些分子式，"
                "是在「假设它真的是样品成分」的前提下推出来的 —— "
                "如果诊断没错，它们都不用看。")
            self.cand_hint.setStyleSheet(
                f"color:{POLLUTE_STYLE['pollution'][0]};")
        elif _pv == "early":
            self.cand_hint.setText(
                "⚠ 这个峰的峰顶几乎在死体积里，可能没在柱上保留。"
                "下面的分子式是「假设它真是样品成分」算出来的，"
                "参考价值有限。")
            self.cand_hint.setStyleSheet(
                f"color:{POLLUTE_STYLE['early'][0]};")
        elif _pfull:
            # 全 RT 有响应但库里没有身份（2026-12-24）
            # ------------------------------------
            # 这一档的说法要比「形状异常」更明确：不是形状怪，
            # 是**这个信号贯穿了整条梯度**，说明它不依赖色谱保留。
            self.cand_hint.setText(
                "⚠ 这个信号贯穿了整条梯度（首尾都还有响应），"
                "可能不是正常的化合物。下面这些分子式是在「假设它真的是"
                "样品成分」的前提下推出来的 —— 先看左侧的诊断卡片。")
            self.cand_hint.setStyleSheet(
                f"color:{POLLUTE_STYLE['suspect'][0]};")
        elif _podd:
            # 形状异常但还没定案的 suspect（2026-12-24）
            # --------------------------------------
            # 这一档最容易读错：表格里列着 5 个分子式，第一个还带
            # 「可能 5 个」的展开箭头，看起来像有答案。但如果我们
            # 已经在说明「这形状不像单个化合物」，那这些分子式只是
            # 「假如它是真的」的产物，不能当结果看。
            self.cand_hint.setText(
                "⚠ 这个信号的形状可能不正常（不像单个化合物的峰）。"
                "下面这些分子式，是在「假设它真的是样品成分」的前提下"
                "推出来的 —— 先看左侧的诊断卡片。")
            self.cand_hint.setStyleSheet(
                f"color:{POLLUTE_STYLE['suspect'][0]};")
        else:
            self.cand_hint.setText(
                "选中任意一行，下面会列出这个分子式对应的全部可能化合物。")
            self.cand_hint.setStyleSheet("")
        self._render_evidence(res)
        self._render_table(res)
        self._render_adducts(res)
        self._render_warnings(res.get("warnings") or [])
        self.raw_out.setPlainText(solver.format_result(res))
        self.copy_btn.setEnabled(True)

        # 默认选中第一行，同位素/碎片 Tab 立刻有内容
        #
        # 🚨 不能只靠 selectRow(0) 触发渲染（2026-12-22 泰哥实测发现）
        # ------------------------------------------------------
        # `selectRow(0)` 在「第 0 行本来就已经选中」时**不发 itemSelectionChanged
        # 信号**。所以连续分析第二个峰时，_on_candidate_selected 根本不会被调用，
        # 同位素 Tab 和二级谱 Tab 会一直停在**上一个峰**的内容上。
        #
        # 症状：报告里有 12 个碎片，二级谱 Tab 却显示「这次没有」。
        # 而且这个 bug 只在「连续分析且第一次也是第 0 行」时出现 ——
        # 单次分析完全正常，所以离屏截图一直没抓到。
        #
        # 修法：选行之外，**再显式渲染一次**。不依赖信号链路。
        cands = res.get("candidates") or []
        if cands:
            self.table.selectRow(0)
            self._render_isotope_for(cands[0])
            self._render_ms2_for(cands[0])
            self._render_compounds_for(cands[0])
        else:
            self.comp_title.setText("可能的化合物")
            self.comp_table.setRowCount(0)
            self._fit_comp_table(1)

        # RDBE 页整页渲染（2026-12-23）
        # 这一页不跟候选行走 —— 它的两块内容（剔除账本、脂质解码）
        # 都是**全局**的：账本是整轮枚举的，解码覆盖所有候选。
        # 跟行走的话，点第 3 名会看到一个只有一行的账本，反而更乱。
        self._render_rdbe(res)

        # 状态栏也用分数口径（2026-12-24 修不一致）
        # 之前徽章按分数、状态栏按 reliability，同一个结果两处说法不同：
        # 徽章「中等」而状态栏「低可信」。统一从分数推。
        #
        # ⚠️ 污染/死体积峰时状态栏也不许报分数（2026-12-24）——
        # 否则左上角徽章写着「先看污染诊断」，底下状态栏还在说
        # 「完成：C8H4O3（低可信 36 分）」，等于又把它当答案了。
        #
        # 🚨 「形状异常」的 suspect 同理（2026-12-24 第二批）
        # ------------------------------------------
        # 那时徽章写「先看形状」、评分板写「这次不打分」，
        # 状态栏再报「低可信 34 分」就是第三套口径，又回去了。
        _pol2 = res.get("_pollution") or {}
        _odd2 = bool(_pol2.get("too_wide") or _pol2.get("gradient_like"))
        _full2 = bool(_pol2.get("full_rt"))
        if _pol2.get("verdict") in ("pollute", "early") or _odd2 or _full2:
            if _full2 and _pol2.get("verdict") == "suspect":
                self._set_status(
                    "这个信号贯穿了整条梯度，可能不是正常的化合物 —— "
                    "先看左侧的诊断卡片。")
                return
            if _odd2 and _pol2.get("verdict") == "suspect":
                self._set_status(
                    "这个信号的形状可能不正常（不像单个化合物的峰），"
                    "先看左侧的诊断卡片。")
                return
            try:
                import pollution as _pl
                _vt = _pl.verdict_label(_pol2.get("verdict"))
            except Exception:
                _vt = "可疑"
            self._set_status(
                f"这个 m/z 可能不是样品成分（{_vt}），先看左侧的诊断卡片。"
            )
            return

        g = solver.grade_result(res)
        total = g.get("total", 0) if g.get("available") else 0
        rel = ("high" if total >= 70 else "medium" if total >= 50 else "low") \
            if g.get("available") else "low"
        n = res.get("n_candidates_total", 0)
        self._set_status(
            f"完成：{res.get('top_formula') or '—'}"
            f"（{RELIABILITY_LABEL.get(rel, rel)} {total} 分），"
            f"共 {n} 个候选式。"
        )

    def _render_conclusion(self, res):
        # 🚨 徽章改成「由分数决定」，不再直接用 reliability（2026-12-23）
        # ------------------------------------------------------------
        # 加了评分板之后出现了两套口径：
        #   徽章说「高可信」（来自 solve._assess_reliability 的领域规则判断）
        #   评分板说「52 分、中等，只能当参考」
        # 实测 m/z 664.4518 就是这样 —— 同位素 M+1 只有理论的 0.63 倍，
        # 领域规则认为「还没到全盘否定的程度」判了高可信，但分数诚实地
        # 只有 52。两行字自相矛盾，用户只会更困惑。
        #
        # 所以徽章统一从分数推：≥70 高、≥50 中、其余低。
        # reliability_note 那段详细解释照旧显示 —— 它说的是「为什么」，
        # 徽章说的是「多好」，分工明确。
        g = solver.grade_result(res)
        total = g.get("total", 0) if g.get("available") else 0
        if not g.get("available"):
            rel = "low"
        elif total >= 70:
            rel = "high"
        elif total >= 50:
            rel = "medium"
        else:
            rel = "low"
        color = RELIABILITY_COLOR.get(rel, C_LOW)
        bg = RELIABILITY_BG.get(rel, C_LOW_BG)
        self.rel_badge.setText(RELIABILITY_LABEL.get(rel, rel))
        self.rel_badge.setStyleSheet(
            f"background:{bg}; color:{color}; border-radius:9px;"
            f" padding:3px 14px; font-weight:700; font-size:8.5pt;"
        )

        # ⚠️ 必须清掉空态设的灰色内联样式，否则有结果时式名还是浅灰的
        #    （2026-12-22 截图发现：C10H14N4O4P2 显示成 #cbd5e1 淡字）
        #    置空后自动回落到 QSS 里的 #topFormula 规则。
        self.top_formula.setStyleSheet("")
        self.top_formula.setText(res.get("top_formula") or "—")
        conf = res.get("top_confidence") or 0.0
        n = res.get("n_candidates_total", 0)
        # 「置信度 xx%」这个说法容易和评分板混淆（2026-12-23）
        # --------------------------------------------------
        # confidence 是**相对**值：所有候选归一化后 Top1 占多少。
        # 20 个候选里占 12% 和有 2 个候选时占 95%，说的是「领先第二名多少」，
        # 不是「这个答案有多对」。评分板上的才是绝对评价。
        # 所以这里改成说清是「相对领先」，避免用户拿 12% 去和 34 分对照。
        if n <= 1:
            self.top_conf.setText(f"唯一候选 · 中性质量 {res.get('neutral_mass', 0):.4f}")
        else:
            self.top_conf.setText(
                f"相对领先 {conf*100:.0f}% · 共 {n} 个候选 · "
                f"中性质量 {res.get('neutral_mass', 0):.4f}"
            )
        self.rel_note.setText(res.get("reliability_note") or "")
        fit_wrapped(self.rel_note)

        # 评分板（2026-12-23）
        # 分数是「这次证据值不值得信」的绝对评价，跟候选排序（相对比较）
        # 是两回事。所以这里单独算，不复用 confidence。
        self.score_board.set_grade(solver.grade_result(res))

        # 🚨 判成污染/死体积峰时，评分板要改口径（2026-12-24 看截图发现）
        # ----------------------------------------------------------
        # 截图里出现过这种自相矛盾的画面：
        #     左上角：「36 分 · 低可信 · 证据不足，别直接采信」
        #     紧下方：「⚠ 这个峰可能是背景污染」
        # 两条都对，但放在一起用户无所适从 —— 36 分是在**认真地
        # 给一个污染物打分**，那个分数本身就没有意义。
        #
        # 更糟的是，候选表里还列着「邻苯二甲酸酐」、化合物表里列着
        # 「phthalic anhydride」—— 用户会以为这就是答案。
        #
        # 所以：判定是污染或死体积峰时，把「可信度」改成「这个峰不该
        # 继续分析」，并且明说下面的分子式只是"如果它是真的"会是什么。
        _pol = res.get("_pollution") or {}
        _v = _pol.get("verdict")

        # 🚨 「形状异常」的 suspect 也不能给分数（2026-12-24 看截图发现）
        # ----------------------------------------------------------
        # 加了「极宽」和「梯度跟随型」两条判据后，多了一种情况：
        #     判 suspect，但理由是「这个信号的形状不像单个化合物的峰」。
        # 截图里 102.0918 就是这样：
        #     左上角「34 分 · 低可信 · 证据不足，别直接采信」
        #     下方「这个信号的形状不正常…不像单个化合物的峰」
        # 34 分看起来像「这次分析质量一般」，实际意思是「这个峰可能
        # 根本不是样品成分」—— 完全不同的处境，用户会读错。
        #
        # 所以这两种形状异常也走「不打分」，但不改徽章口径 ——
        # 它毕竟还是 suspect，不是已经判定的污染，说「先看污染诊断」
        # 太重了。徽章写「先看形状」，把解释交给评分板。
        #
        # 🚨 full_rt 那一档另有说法（2026-12-24 泰哥定）
        # -----------------------------------------
        # 「全 RT 都有响应」不是「形状怪」，而是**信号贯穿整条梯度**，
        # 说明它不依赖色谱保留。徽章写「先看覆盖」更准确 ——
        # 这是位置/覆盖度的证据，不是形状的证据。
        _odd_shape = bool(_pol.get("too_wide") or _pol.get("gradient_like"))
        _full_rt = bool(_pol.get("full_rt"))

        if _v in ("pollute", "early") or _odd_shape or _full_rt:
            if _v == "pollute":
                self.rel_badge.setText("先看污染诊断")
                self.score_board.set_blocked(
                    "这次不打分。\n\n"
                    "评分是在「假设这个峰是样品成分」的前提下算的。"
                    "既然它更可能是背景污染，这个分数就不成立。\n\n"
                    "右边那些分子式和化合物，也都是在同一个假设下推出来的 —— "
                    "先看下面的干扰诊断卡片。")
            elif _v == "early":
                self.rel_badge.setText("先看位置")
                self.score_board.set_blocked(
                    "这次不打分。\n\n"
                    "峰顶落在死体积区，更像随流动相一起冲出来的东西，"
                    "不是柱上分离出来的成分。\n\n"
                    "先看下面的位置诊断卡片。")
            elif _full_rt:
                self.rel_badge.setText("先看覆盖")
                self.score_board.set_blocked(
                    "这次不打分。\n\n"
                    "这个信号贯穿了整条梯度 —— 首尾都还有实打实的响应。"
                    "化合物要在柱上保留才会被洗脱，信号只能出现在一段有限的"
                    "时间窗里，所以它更可能是背景而不是样品成分。\n\n"
                    "这时候「分子式推得准不准」已经不是主要问题了。"
                    "先看下面的诊断卡片。")
            else:
                # suspect + 形状异常：分数同样不该出现
                self.rel_badge.setText("先看形状")
                if _pol.get("too_wide"):
                    self.score_board.set_blocked(
                        "这次不打分。\n\n"
                        "这个信号的半高宽占了小半条梯度 —— 那不是单个化合物"
                        "洗脱出来该有的形状，所以「分子式推得准不准」这个"
                        "问题已经不重要了。\n\n"
                        "它可能是几个组分连着流出，也可能是背景在随梯度"
                        "持续洗出。先看下面的形状诊断卡片。")
                else:
                    self.score_board.set_blocked(
                        "这次不打分。\n\n"
                        "这个信号从头到尾都测得到、幅度却很低，中段还鼓成"
                        "一个宽包 —— 这种「强度不固定」的样子不像洗脱出来"
                        "的化合物，更像背景跟着梯度在变。\n\n"
                        "先看下面的形状诊断卡片。")
            self.rel_note.setText("")
            if _v == "pollute":
                _pc = POLLUTE_STYLE["pollution"]
            elif _v == "early":
                _pc = POLLUTE_STYLE["early"]
            else:
                _pc = POLLUTE_STYLE["suspect"]
            self.rel_badge.setStyleSheet(
                f"background:{_pc[1]}; color:{_pc[0]}; border-radius:9px;"
                f" padding:3px 14px; font-weight:700; font-size:8.5pt;"
            )
        else:
            self.score_board.set_blocked("")
            self.rel_note.setText(res.get("reliability_note") or "")
            fit_wrapped(self.rel_note)

    def _render_evidence(self, res):
        """左侧「依据」：按条目排版，不是一段话。

        🚨 为什么重写（2026-12-23 泰哥指出）
        ----------------------------------
        原来是 4 行用全角空格拼起来的纯文本，全部挤在一段里：
            输入 182.0817　POS　[M+H]+　±5 ppm
            MS1 取自 scan 4196　RT 4.57 min　该谱 821 个峰
            同位素（电荷 1，质量 good，母峰占基峰 84.8%）：M+1=10.3% ...
            二级谱 scan 4242　12 个碎片　12 个碎片中 9 个能解释，...
        问题：全是字，找「电荷是几」「母峰占多少」得逐字扫；第 3、4 行
        太长，自动换行后和下一行糊在一起。

        ── 排版试了三版（前两版都被截图打回）──────────────────────────
        第一版：QLabel 富文本 `<td width="74">` 做两列表格。
          → QLabel 的富文本引擎对 td width 只当建议，「母峰强度」被
            截成「母峰强」，「碎片解释」也短一截。**不可用。**
        第二版：标签右侧补全角空格对齐。
          → 中英文混排算不准（`MS1 来源` 里 MS1 比汉字窄），还是错位。
        第三版（现在）：**QGridLayout + 真实 QLabel**。
          标签一列、值一列，列宽由布局管理器按内容算，
          还能给分组加小标题和分隔线 —— 富文本做不到的事。

        ── 分组 ────────────────────────────────────────────────────
        条目不是平铺的，按来源分成三组，每组一个灰色小标题。
        这样 12 行也一眼能看出结构。

        ⚠️ 组名用「同位素峰分析」「二级谱图分析」（2026-12-23 泰哥改）
        原先是「一级谱」「二级谱」—— 但「一级谱」这个词在质谱里
        指的是**整张 MS1 全谱**，而这个面板里其实只讲**母峰的
        同位素峰簇**，用「一级谱」名不副实。改成「同位素峰分析」
        说的是实际内容。「二级谱」加「图」也一样，下方确实画了谱图。
        """
        # 清空上次的内容
        #
        # ⚠️ deleteLater() 之后还要 setParent(None)（2026-12-23 截图发现）
        # ----------------------------------------------------------
        # takeAt() 只是把 item 从布局里摘掉，widget 本身还活着、
        # 还贴在原来的位置上。deleteLater() 要等事件循环空闲才真正销毁 ——
        # 而在这个函数里紧接着就 addWidget 新的一批，**旧的还没被删**，
        # 于是新旧两批控件叠在同一个位置。
        #
        # 症状（真实截图）：依据卡里「还行分析结果」和「m/z / POS…」
        # 压在一起；上一次的词条残留成一片糊。
        # 修法：立刻 setParent(None) 把它从父控件上摘下来（不可见），
        #      再 deleteLater() 让 Qt 稍后回收内存。
        while self.evid_grid.count():
            it = self.evid_grid.takeAt(0)
            w = it.widget()
            if w is not None:
                w.setParent(None)
                w.deleteLater()

        q = res["query"]

        # ---- 第 1 组：输入 ----
        grp_input = [
            ("m/z", f"{q['mz']:.4f}"),
            ("模式", f"{q['polarity']}　{q['adduct']}　±{q['ppm']:g} ppm"),
        ]

        # ---- 第 2 组：同位素峰 ----
        grp_ms1 = []
        sp = res.get("spectrum")
        if sp:
            grp_ms1.append(("来源", f"scan {sp['scan']}"))
            grp_ms1.append(("保留时间", f"{sp['rt']:.2f} min"))
            grp_ms1.append(("峰数", f"{sp['n_peaks']} 个"))
        iso = res.get("isotope")
        if iso:
            its = iso.get("isotopes") or []
            qtxt = {"good": "好", "fair": "一般", "poor": "差"}.get(
                iso.get("quality"), iso.get("quality") or "—")
            grp_ms1.append(("电荷", str(iso["charge"])))
            grp_ms1.append(("同位素质量", qtxt))
            grp_ms1.append(
                ("母峰强度", f"占基峰 {iso['seed_rel_to_base']:.1f}%"))
            if len(its) > 1:
                ratios = "　".join(
                    f"{i['label']} {i['rel']:.1f}%" for i in its[1:])
                grp_ms1.append(("伴峰比例", ratios))
            else:
                grp_ms1.append(("伴峰", "无"))
        elif q.get("has_isotope"):
            grp_ms1.append(("同位素", "已用于打分"))
        else:
            grp_ms1.append(("同位素", "没有（只按质量推断）"))

        # ---- 第 3 组：二级谱图 ----
        grp_ms2 = []
        m2 = res.get("ms2")
        if m2:
            grp_ms2.append(("来源", f"scan {m2['scan']}"))
            grp_ms2.append(("碎片数", f"{m2['n_frags']} 个"))
            note = m2.get("note") or ""
            if note:
                grp_ms2.append(("解释情况", note))
        else:
            grp_ms2.append(("二级谱图", "没有"))

        groups = [("输入", grp_input), ("同位素峰分析", grp_ms1)]
        if m2:
            groups.append(("二级谱图分析", grp_ms2))

        row = 0
        for gi, (gname, items) in enumerate(groups):
            if gi > 0:
                # 分隔线：一条淡横线，跨两列
                line = QFrame()
                line.setFrameShape(QFrame.HLine)
                line.setStyleSheet(f"background:{BORDER}; max-height:1px;")
                line.setFixedHeight(1)
                self.evid_grid.addWidget(line, row, 0, 1, 2)
                row += 1
            gt = QLabel(gname)
            gt.setObjectName("evidGroup")
            self.evid_grid.addWidget(gt, row, 0, 1, 2)
            row += 1
            for k, v in items:
                kt = QLabel(k)
                kt.setObjectName("evidKey")
                kt.setAlignment(Qt.AlignLeft | Qt.AlignTop)
                vt = QLabel(v)
                vt.setObjectName("evidVal")
                vt.setWordWrap(True)
                vt.setTextInteractionFlags(Qt.TextSelectableByMouse)
                self.evid_grid.addWidget(kt, row, 0, Qt.AlignLeft | Qt.AlignTop)
                self.evid_grid.addWidget(vt, row, 1)
                row += 1
        # 标签列定宽 64px：最长标签是「保留时间」「同位素质量」（4~5 字），
        # 给到 64 之后所有值都从同一位置开始，纵向扫读容易。
        # （富文本做不到这点，才改用 QGridLayout —— 见方法开头注释）
        self.evid_grid.setColumnMinimumWidth(0, 64)
        self.evid_grid.setColumnStretch(0, 0)
        self.evid_grid.setColumnStretch(1, 1)
        # 底部留一点空隙
        self.evid_grid.setRowStretch(row, 1)

    def _clear_evidence(self):
        """清空依据网格，放一行「—」。"""
        while self.evid_grid.count():
            it = self.evid_grid.takeAt(0)
            w = it.widget()
            if w is not None:
                # 同 _render_evidence：先摘下来再删，否则新旧叠在一起
                w.setParent(None)
                w.deleteLater()
        lab = QLabel("—")
        lab.setObjectName("evidBody")
        self.evid_grid.addWidget(lab, 0, 0, 1, 2)

    # ── 污染诊断渲染（2026-12-24）──────────────────────────────────
    def _render_pollution(self, res):
        """分析完，先判断这个峰是不是背景污染。

        🚨 为什么要在最前面做（2026-12-24）
        ---------------------------------
        如果一个 m/z 根本就是 PEG 或增塑剂的碎片，那么后面推出来的
        分子式、RDBE、同位素吻合度全都没有意义 —— 我们在认真地给
        一个垃圾做结构解析。用户最该先看到的是「这是脏东西」，
        而不是一张看起来很专业的候选表。

        但不是所有情况都能确定。判成「可疑」时也如实说可疑，
        并把理由摊开来 —— 让用户自己判断，比替他下结论有用。
        """
        self.pollute_card.hide()
        if not res:
            return
        info = res.get("_pollution")
        if not info:
            return

        verdict = info.get("verdict")
        label = {"pollute": "pollution", "suspect": "suspect",
                 "early": "early"}.get(verdict, "pass")
        color, bg, title = POLLUTE_STYLE[label]

        # 🚨 full_rt 要换标题（2026-12-24 看截图发现）
        # --------------------------------------
        # 「? 这个峰有些可疑」这个说法是给「形态不太典型」准备的。
        # 但全 RT 响应不是「有点可疑」，它是一条很硬的观察 ——
        # 信号不依赖保留，这本身就足以让人先别往下看分子式。
        # 沿用原来的标题会把这件事说轻了。
        if info.get("full_rt") and verdict == "suspect":
            title = "⚠ 这个峰贯穿了整条梯度"

        # 🚨 空白比对给了实测结论时，标题以它为准（2026-12-25）
        # ------------------------------------------------
        # 「确认为背景」和「空白里没有」这两种结论，证据等级比形状推断
        # 高一整档 —— 标题上必须体现出来，否则用户看到的还是那句
        # 泛泛的「这个峰贯穿了整条梯度」，不会意识到这次是真查过了空白。
        _bt = info.get("blank_title")
        if _bt:
            title = _bt
            # confirm 是「确认了」，用污染色；overturn 是「推翻了」，
            # 降到可疑色 —— 图上颜色跟着证据走，不能还留着红色吓人。
            _b = info.get("blank") or {}
            if _b.get("state") == "overturn":
                color, bg = POLLUTE_STYLE["suspect"][0], POLLUTE_STYLE["suspect"][1]

        self.pollute_card.setStyleSheet(
            f"#polluteCard {{ background:{bg}; border:1px solid {color}44;"
            f" border-radius:10px; }}"
            f"#polluteTitle {{ color:{color}; font-weight:700; font-size:9.5pt; }}"
            f"#polluteBody {{ color:{TEXT}; font-size:8.5pt; }}"
        )
        self.pollute_title.setText(title)

        lines = []
        # ① 结论一句话
        #
        # 🚨 suspect 的内部成因不一样，措辞不能一概而论（2026-12-24）
        # --------------------------------------------------
        # 加了「极宽」和「梯度跟随型」两条判据后，suspect 至少有四种来源，
        # 而它们的确定程度差别很大：
        #   形态很像但库里没有      → 我们说不出它是什么，只能说可疑
        #   形态一般但库命中        → 身份对上了，只是形状不典型
        #   宽到 40%+ 但库里没有    → **形状本身已经不像正常色谱峰了**
        #   贴地铺满 + 宽鼓包       → 看着像梯度跟随型污染，但没身份
        # 第三种最容易被用户低估（「可疑」听起来像没事），必须单独说重一点。
        hit = info.get("lib_hit")
        _shape = info.get("shape") or {}
        _very_wide = (float(_shape.get("w50_frac") or 0) >= 0.40
                      and float(_shape.get("detect_rate") or 0) >= 0.90)
        _gradient = (float(_shape.get("detect_rate") or 0) >= 0.90
                     and float(_shape.get("med_ratio") or 1) < 0.12
                     and float(_shape.get("w50_frac") or 0) >= 0.08
                     and float(_shape.get("w10_frac") or 0) >= 0.20)
        _full = bool(info.get("full_rt"))
        _bstate = (info.get("blank") or {}).get("state")

        # 🚨 空白比对给出实测结论时，结论句必须以它开头（2026-12-25）
        # ---------------------------------------------------
        # 这是这一版最重要的分寸：**有 blank 和没 blank，是两种证据等级**。
        #   有 blank → 实测对比，可以说得实（「空白里也有」「空白里没有」）
        #   没 blank → 形状推断，只能说「可能」
        # 如果两种情况共用同一句结论，用户永远分不清哪句是测出来的、
        # 哪句是猜的 —— 这个区别比判定本身更重要。
        #
        # ⚠️ 实测句放最前面，形状句退到后面作为补充，
        #    而且要明确写「另外，从峰形上看」——那是在交代证据的层次。
        #
        # 🚨 incomparable 不进这两支（2026-12-25）
        # -------------------------------------
        # 「空白条件不一致」不是一条关于这个 m/z 的结论，它说的是
        # 「这次比对作废」。如果它也占用结论句的位置，用户会以为
        # 软件已经给出了判断；而实际上下面的形状判定照旧有效。
        # 所以它只在 reasons 末尾作为附注出现，结论句仍然走形状那一套。
        if _bstate == "confirm":
            lines.append(
                "<b>这个信号在空白里也有，可以确认是背景，不是样品成分。</b>"
                "这是拿空白进样实测对比出来的，不是从峰形推断的。")
            if _full:
                lines.append("另外，仅从峰形上看，它也贯穿了整条梯度 —— "
                             "两条证据指向同一个结论。")
        elif _bstate == "overturn":
            lines.append(
                "<b>空白里没有这个信号，所以它不像是系统背景。</b>"
                "但它本身仍然不正常（不依赖色谱保留），"
                "来源更可能在样品一侧。")
        elif _full and verdict in ("pollute", "suspect"):
            # 🚨 「全 RT 有响应」值得单独一套说法（2026-12-24 泰哥定）
            # ------------------------------------------------
            # 这一类的证据不是「形状怪」，而是**信号不依赖色谱保留**。
            # 这比形状更根本，所以放最前面说，而不是埋在理由里。
            #
            # ⚠️ 结论句必须短（2026-12-24 看渲染图发现）
            # --------------------------------------
            # 第一版把「首尾都有响应 + 化合物要在柱上保留才会被洗脱 +
            # 信号不该铺满全程」也写进了结论句，结果下面 reasons 里
            # 同样的意思又说了一遍，整张卡片读起来在绕圈。
            # 分工定死：**结论句只下判断，证据全部交给 reasons。**
            if hit:
                lines.append(
                    f"<b>这个信号贯穿了整条梯度，可能不是正常的化合物。</b> "
                    f"它和干扰库里的「{_esc(hit.get('name',''))}」对得上。")
            else:
                lines.append(
                    "<b>这个信号贯穿了整条梯度，可能不是正常的化合物。</b>")
        elif verdict == "pollute" and hit:
            lines.append(
                f"<b>这个 m/z 很可能是背景污染，而不是样品成分。</b> "
                f"它和干扰库里的「{_esc(hit.get('name',''))}」对得上。")
        elif verdict == "pollute":
            lines.append("<b>这个 m/z 的形态像背景污染。</b>"
                         "但库里没有能对上的已知污染物。")
        elif verdict == "suspect" and _very_wide:
            lines.append(
                "<b>这个信号的形状不正常，但库里没有能对上的条目。</b>"
                "它的半高宽占了小半条梯度 —— 单凭这一点就不像单个化合物的峰，"
                "不过说不出它具体是什么，所以只到这里。")
        elif verdict == "suspect" and _gradient:
            lines.append(
                "<b>这个信号像是随梯度一起变化的背景，但还不能定案。</b>"
                "它从头到尾都测得到、幅度却很低，中段还鼓成一个宽包 —— "
                "这种「强度不固定」的样子不像洗脱出来的化合物。")
        elif verdict == "suspect":
            lines.append("<b>这个 m/z 有些可疑，但还不能确定是污染。</b>")
        elif verdict == "early":
            # 这一类既不是"脏"，也不是"样品成分"，措辞要分清
            lines.append(
                "<b>这个峰可能根本没在色谱柱上保留。</b>"
                "它在整条梯度最开头就冲到最高，之后一路很低 —— "
                "更像随死体积一起流出的东西，不像样品里的成分。")
        else:
            lines.append("这个 m/z 看起来是正常的色谱峰，不像背景污染。")

        # ② 依据：为什么这么判
        # 🚨 要滤掉和结论重复的句子（2026-12-24 看渲染图发现）
        # ------------------------------------------------
        # 结论句已经写了「它和干扰库里的 DBP 对得上」，
        # 第一条理由紧接着又说「形态像背景污染，且和干扰库里已知污染物对得上」——
        # 同一件事说两遍。用户读完只记住了重复，没得到新信息。
        #
        # 两条规则：
        #   ① 结论句里已经有「库」，理由里带「库」的就是重复的
        #   ② 理由里出现了结论句的关键判断词（如「没在色谱柱上保留」），也是重复
        #
        # 🚨 full_rt 的过滤规则不一样，别照抄（2026-12-24）
        # --------------------------------------------
        # 结论句已经说了「贯穿了整条梯度」。full_rt 的 reasons[0] 里
        # 带着具体数字（100% 的扫描、首尾 1.5e+07）—— **这个数字不能删**，
        # 它是用户唯一能自己复核的实测量。所以不能整条滤掉，
        # 而是把和结论句重合的那半句「这个信号贯穿了整条梯度：」摘掉，
        # 只留下数值部分。
        reasons = list(info.get("reasons") or [])
        # 🚨 有空白实测时，reasons[0] 已经是实测句，不是 full_rt 那句（2026-12-25）
        # ------------------------------------------------------------------
        # 原来的去重逻辑认死「reasons[0] 就是 full_rt 的形态句」，
        # 于是会去剥它的前缀。现在实测句排在前面，reasons[0] 是
        # 「对比过空白进样：……」，剥前缀剥不动（只是白跑一遍），
        # 但 `reasons[0] = _r0` 会把它原样写回 —— 真正该处理的
        # full_rt 句被留在了 reasons[1]，没被去重。
        # 所以要先找到那条真正的 full_rt 形态句再处理，不能认死下标 0。
        _r0_idx = 0
        if _bstate in ("confirm", "overturn"):
            for _i, _r in enumerate(reasons):
                if _r.startswith("这个信号贯穿了整条梯度"):
                    _r0_idx = _i
                    break
            else:
                _r0_idx = -1        # 没有那句，不用处理
        if _full and reasons and _r0_idx >= 0:
            _r0 = reasons[_r0_idx]
            # ① 结论句已经说了「贯穿了整条梯度」，这个开头是重复的
            for _dup in ("这个信号贯穿了整条梯度：", "这个信号贯穿了整条梯度,"):
                if _r0.startswith(_dup):
                    _r0 = _r0[len(_dup):].strip()
                    break
            # ② hit 存在时结论句也说了「和 xxx 对得上」，
            #    理由末尾那半句「m/z 还对上了干扰库里的「TEA」」同理
            #    （2026-12-24 看 fullrt_tea 截图发现整张卡片同一件事说了三遍）
            if hit:
                _cut = _r0.find("m/z 还对上了干扰库里的")
                if _cut < 0:
                    _cut = _r0.find("m/z 还对上了")
                if _cut > 0:
                    # 🚨 剥完必须补回句号（2026-12-25 看 confirm 截图发现）
                    # 原来只 rstrip("，, 。")，把结尾标点一起去掉了，
                    # 界面上就出现一条没有句号、悬在那里的话：
                    #   「……连梯度的首尾都还有 4.9e+06 的响应」
                    # 中文正文里每条理由都是完整句子，缺标点看着像被截断。
                    _r0 = _r0[:_cut].rstrip("，, 。；; ") + "。"
            reasons[_r0_idx] = _r0
        if hit and verdict == "pollute":
            # 🚨 别把实测句也滤掉（2026-12-25）
            # 实测句里也提到「干扰库里没有能对上的条目」之类，
            # 按「带库字就删」会误删 —— 而它是这张卡片上最硬的证据。
            reasons = [r for r in reasons
                       if "库" not in r or r.startswith("对比过空白进样")]
        if verdict == "early":
            reasons = [r for r in reasons if "没在色谱柱上保留" not in r]
        if reasons:
            # 🚨 full_rt 要显示全部理由，不能砍到 3 条（2026-12-24）
            # ------------------------------------------------
            # full_rt 有 4 条理由，第 3 条是「背景和真峰可能叠在同一个 m/z 上」
            # —— 那是这条判据的根本局限，用户确认过鉴定结果时会拿它反驳，
            # 砍掉就等于不解释。用 [:3] 会把它挤到第 4 位而删掉。
            #
            # ⚠️ 别为了省版面砍这条：界面可以长，但不能让用户以为
            #    软件在否定他已经验证过的结论。
            #
            # 🚨 有空白实测时同样要放宽（2026-12-25）
            # ----------------------------------
            # 实测句（1~2 条）是排在 reasons 最前面的，如果还按 3 条截，
            # 第 3 条往往就是「叠加局限」那条被挤掉，或者只留下实测句、
            # 把形状证据全砍光 —— 用户就看不到「为什么形状也像」了。
            # 有实测就给 5 条：2 条实测 + 3 条形状，两边都够看。
            #
            # 🚨 incomparable 的附注绝对不能被截掉（2026-12-25）
            # ------------------------------------------
            # 它挂在 reasons **末尾**，按条数截一定先被砍。
            # 而它说的是「这份空白用不上，请换一张」—— 用户不看到这句，
            # 就会以为空白比对已经生效了，下次还拿错批次的数据来比。
            # 所以这一档按「完整长度」显示，一条不删。
            if _bstate == "incomparable":
                _keep = len(reasons)
            elif _bstate in ("confirm", "overturn"):
                _keep = 5
            elif _full:
                _keep = 4
            else:
                _keep = 3
            # ⚠️ 顺序：先 _esc 再 _md_bold（2026-12-25）
            # 理由文案里的 **重点** 是 Markdown 写法，QLabel 不认，
            # 不转就会原样显示两个星号。_md_bold 必须在转义之后跑。
            lines.append("<br>".join(_md_bold(_esc(r)) for r in reasons[:_keep]))

        # ③ 库命中的详细归属
        if hit:
            alts = hit.get("alts") or []
            if len(alts) > 1:
                lines.append(
                    "同一质量数下可能的归属："
                    + "、".join(_esc(a.split("·")[0].strip())
                                for a in alts[:4]))
            origin = hit.get("origin")
            if origin:
                lines.append(f"常见来源：{_esc(origin)}")
            srcs = hit.get("sources") or []
            if srcs:
                lines.append(f"<span style='color:{MUTED}'>"
                             f"数据来源：{'、'.join(srcs)}</span>")

        self.pollute_body.setText("<br>".join(lines))
        # 同样要手动量高度：QLabel 对中文换行点估得偏少，不给就是文字被切
        fit_wrapped(self.pollute_body)
        self.pollute_card.show()

    def _on_query_contaminant(self):
        """点按钮跳到干扰查询页，用当前 m/z 查一遍。"""
        if self.contam_tab is None:
            return
        mz = None
        try:
            mz = float(self.mz_edit.text().strip())
        except ValueError:
            pass
        idx = self.tabs.indexOf(self.contam_tab)
        if idx >= 0:
            self.tabs.setCurrentIndex(idx)
        self.contam_tab.focus_search(mz)


    @staticmethod
    def _rdbe_tooltip(cand) -> str:
        """候选行的 RDBE 悬停提示：怎么算的、能怎么拆、上界在哪。

        🚨 只说「允许」，不说「含有」（2026-12-23 泰哥定的红线）
        ---------------------------------------------------
        tooltip 是最容易被截图转发的界面元素，也是最容易被读成
        「软件说这个化合物有 1 个苯环」的地方。同一个分子式下，
        「1 苯环 + 1 羰基」和「5 个孤立双键」的精确质量、同位素
        分布完全一样 —— MS1 分不开，MS2 也未必分得开。

        所以这里只给三类内容：计算过程（可复核）、上界（必然成立）、
        直接排除（能真否掉结构）。**不下任何结构结论。**
        """
        comp = cand.get("comp") or {}
        if not comp:
            return ""
        try:
            b = core.rdbe_breakdown(comp)
        except Exception:
            return ""
        t = b["terms"]
        d = b["rdbe"]
        lines = [f"RDBE = {d:g}", ""]

        # 计算过程
        if t["N"] or t["P"]:
            lines.append("%d − (%d + %d)/2 + (%d + %d)/2 + 1 = %g" % (
                t["C"], t["H"], t["halogen"], t["N"], t["P"], d))
        else:
            lines.append("%d − (%d + %d)/2 + 1 = %g" % (
                t["C"], t["H"], t["halogen"], d))

        if not b["integer"] or d < 0:
            lines.append("")
            lines.append("RDBE 为负或非整数，中性分子不成立。")
            return "\n".join(lines)

        r = int(round(d))
        lines.append("")
        if r == 0:
            lines.append("0 个当量 —— 完全饱和：无环、无双键、无三键")
        else:
            lines.append(f"{r} 个当量可以这样分配（共 {len(b['splits'])} 种）：")
            for sp in b["splits"][:6]:
                bits = []
                if sp["ring"]:
                    bits.append(f"环{sp['ring']}")
                if sp["double"]:
                    bits.append(f"双键{sp['double']}")
                if sp["triple"]:
                    bits.append(f"三键{sp['triple']}")
                lines.append("  " + " + ".join(bits) if bits else "  全饱和")
            if len(b["splits"]) > 6:
                lines.append(f"  …另 {len(b['splits']) - 6} 种，见「完整报告」")

        lines.append("")
        lines.append("必然成立的上界：")
        lines.append(f"  环 ≤ {b['max_ring']}　苯环 ≤ {b['max_benzene']}"
                     f"　三键 ≤ {b['max_tb']}")
        if b["max_benzene"] == 0:
            lines.append("  → 一定不含芳香环")
        if b["max_tb"] == 0:
            lines.append("  → 一定不含三键")
        if b["max_ring"] == 0:
            lines.append("  → 一定是开链分子")

        lines.append("")
        lines.append("⚠ 质谱分不开同分异构体。这是「这个分子式允许什么」，")
        lines.append("  不是「这个化合物是什么」。定结构要 MS2 / 标品 / NMR。")
        return "\n".join(lines)

    def _render_table(self, res):
        self._filling_table = True
        cands = res.get("candidates") or []
        self.table.setRowCount(len(cands))

        mono = QFont(FONT_MONO, 9)
        mono.setBold(True)

        for r, c in enumerate(cands):
            it0 = QTableWidgetItem(str(r + 1))
            it0.setTextAlignment(Qt.AlignCenter)
            it0.setForeground(QColor(MUTED))
            self.table.setItem(r, 0, it0)

            it1 = QTableWidgetItem(c["formula"])
            it1.setFont(mono)
            self.table.setItem(r, 1, it1)

            it2 = QTableWidgetItem(f"{c['ppm']:+.2f}")
            it2.setTextAlignment(Qt.AlignRight | Qt.AlignVCenter)
            # 偏差超过 2 ppm 标灰，提示它不是最好的那一档
            it2.setForeground(QColor(TEXT if abs(c["ppm"]) <= 2 else MUTED))
            self.table.setItem(r, 2, it2)

            it3 = QTableWidgetItem(f"{c['rdbe']:.1f}")
            it3.setTextAlignment(Qt.AlignCenter)
            # ── RDBE 列的 tooltip：把拆解直接铺在悬停提示里 ──
            # 2026-12-23 泰哥：「不仅仅是一个数字 5，你评估下能不能办到」。
            # 完整报告里有整节拆解，但工程师是一边扫表一边想的，
            # 让他为了看一个数字去翻报告不现实 —— 悬停就能看。
            #
            # ⚠️ 措辞必须是「允许」不是「含有」。tooltip 是最容易被
            #    截图转发的界面元素，一旦写成「含 1 个苯环」传出去
            #    就是把猜测当结论。所以这里只说「怎么拆」和「上界」。
            it3.setToolTip(self._rdbe_tooltip(c))
            self.table.setItem(r, 3, it3)

            conf = c.get("confidence") or 0.0
            if conf * 100 >= 0.1:
                ctxt = f"{conf*100:.1f}%"
            elif r == 0:
                ctxt = "<0.1%"
            else:
                ctxt = "—"
            it4 = QTableWidgetItem(ctxt)
            it4.setTextAlignment(Qt.AlignRight | Qt.AlignVCenter)
            it4.setForeground(QColor(TEXT if r == 0 else MUTED))
            self.table.setItem(r, 4, it4)

            m = c.get("ms2")
            if not m or not m.get("n_frags"):
                mtxt = "—"
                mcol = MUTED
            elif not m.get("useful", True):
                mtxt = f"{m['explain_rate']*100:.0f}%（判据弱）"
                mcol = MUTED
            else:
                mtxt = f"{m['explain_rate']*100:.0f}% · {m['enrichment']:.2f}"
                mcol = C_HIGH if m["enrichment"] >= 0.45 else (
                    C_MED if m["enrichment"] >= 0.2 else C_LOW
                )
            it5 = QTableWidgetItem(mtxt)
            it5.setTextAlignment(Qt.AlignRight | Qt.AlignVCenter)
            it5.setForeground(QColor(mcol))
            self.table.setItem(r, 5, it5)

            # ── 第 7 列：可能是哪些常见化合物 ──
            # 2026-12-23 泰哥要求「给出最可能 top5 + 化合物类别」。
            # 措辞必须是「可能是」—— 同一个分子式可能有上千个同分异构体，
            # MS1/MS2 都分不开，写「就是」是在骗人。
            #
            # 🚨 显示策略改了三轮（2026-12-23）
            # --------------------------------
            # 第一版：`名字1、名字2、名字3　（类别）`
            #   问题：5 个名字动辄 120 个字符，460px 根本放不下，
            #   截图里直接变成 `L-leucine、L-isoleucine、D-leucine、…`
            #   最要命的「（氨基酸）」被截掉了 —— 而那正是泰哥要的。
            #
            # 第二版：**类别放最前面，名字只留第一个 + 共几个**
            #   `【氨基酸】 L-leucine 等 5 个`
            #   一眼能看到类别，又不丢「具体是哪个」。
            #
            # 第三版（现在）：接入 LIPID MAPS 后加了两件事
            #   ① 用 display_name() 而不是 name —— 脂质的 IUPAC 名
            #      有 60 多个字符（`1-hexadecanoyl-2-(9Z-octadecenoyl)-
            #      sn-glycero-3-phosphocholine`），而脂质组学只认
            #      `PC 34:1`。优先显示 alias。
            #   ② 脂质条目前面加 `脂 ` 标记 —— 脂质和代谢物混在一列里，
            #      标出来才知道这条是 LIPID MAPS 来的。
            # 第四版（2026-12-23 泰哥指出「写 5 个但只能看到 1 个」）：
            #   全部候选已经在**下方明细表**里列出来了，这一列只做摘要，
            #   措辞从「等 5 个」改成「↓ 看下表 5 个」——
            #   否则用户看到「等 5 个」会以为还有东西没显示。
            # 第六版（2026-12-23 泰哥：上面不写化合物名称）
            #   下方已经有「可能的化合物」独立表把 5 个候选全列出来了，
            #   主表这一列再写第一个名字是重复 ——
            #   而且写第一个会让人误以为「就这一个」。
            #   现在只留**类别 + 数量**，做扫读用：
            #       【氨基酸】 ▼ 共 5 个见下表
            #   一眼知道「这是氨基酸类，下面还有 5 个细节」。
            names = compound_name.lookup(c["formula"], limit=5)
            if names:
                cls_list = compound_name.classes_of(c["formula"])
                cls_txt = "、".join(cls_list[:2]) if cls_list else ""
                is_lipid = names[0].get("src") == "LM"
                more = f"　▼ 共 {len(names)} 个见下表"
                tag = "脂 " if is_lipid else ""
                # 类别用【】框起来 —— QTableWidgetItem 只支持纯文本，
                # 没法给同一格里的两段用不同颜色，所以靠符号区分视觉层级。
                txt = f"【{cls_txt}】{tag}{more}" if cls_txt else f"{tag}{more.strip()}"
                it6 = QTableWidgetItem(txt)
                it6.setForeground(QColor(TEXT))
                tip = (f"类别：{cls_txt}\n\n" + self._compound_tip(names)
                       if cls_txt else self._compound_tip(names))
                it6.setToolTip(tip)
            else:
                it6 = QTableWidgetItem("—（库里未收录）")
                it6.setForeground(QColor(MUTED))
                it6.setToolTip(
                    "化合物库里没有这个分子式的记录。\n"
                    "不代表它不存在 —— 只是「不在我们收录的分子式里」，\n"
                    "可能是冷门天然产物、药物、或非生物来源的化合物。")
            self.table.setItem(r, 6, it6)

            if c.get("iso_hard_fail"):
                for col in range(7):
                    it = self.table.item(r, col)
                    if it and col != 1:
                        it.setForeground(QColor("#94a3b8"))
                it1.setToolTip("这个分子式的理论同位素跟实测对不上，已沉到后面")

        # 填完统一刷一遍对齐 —— 比上面逐格设更可靠：
        # 逐格设的话，某天有人新加一列忘了写 setTextAlignment，
        # 那一列就悄悄变成默认左对齐，表面看只有这一列歪了，很难发现。
        # 这里按 _col_aligns 一次性覆盖所有已填充的格子。
        self._apply_col_aligns(self.table)
        self._filling_table = False

    def _render_isotope_for(self, cand):
        res = self.result or {}
        iso = res.get("isotope") or {}
        obs = {i["label"]: i["rel"] for i in (iso.get("isotopes") or [])}
        theo = cand.get("iso_theory") or {}
        self.iso_bar.set_data(obs, theo)

        self.iso_title.setText(
            f"同位素实测 vs 理论 —— {cand['formula']}"
        )

        # ── 上表：实测同位素 ──
        self.iso_obs_table.setRowCount(0)
        if obs:
            self.iso_obs_note.setText(
                "电荷 %d　·　质量 %s　·　母峰占基峰 %.1f%%" % (
                    iso.get("charge", 1), iso.get("quality", "?"),
                    iso.get("seed_rel_to_base", 0)))
            items = iso.get("isotopes") or []
            self.iso_obs_table.setRowCount(len(items))
            for r, it in enumerate(items):
                ppm = it.get("ppm")
                pstr = "—" if ppm is None else f"{ppm:+.2f}"
                cells = [it["label"], f"{it['mz']:.4f}",
                         f"{it['rel']:.1f}%", pstr]
                for c, txt in enumerate(cells):
                    cell = QTableWidgetItem(txt)
                    # 标记列居中，数字列右对齐
                    cell.setTextAlignment(
                        Qt.AlignCenter if c == 0
                        else Qt.AlignRight | Qt.AlignVCenter)
                    if c == 0:
                        cell.setFont(QFont(FONT_MONO, 9))
                    # ppm 偏差大的标橙：这是「这个峰可能混了别的东西」的信号
                    if c == 3 and ppm is not None and abs(ppm) > 10:
                        cell.setForeground(QColor(C_LOW))
                    self.iso_obs_table.setItem(r, c, cell)
            self.iso_obs_table.setVisible(True)
        else:
            self.iso_obs_note.setText(
                "这次没有可用的同位素实测数据（没文件，或簇提不出来）。")
            self.iso_obs_table.setVisible(False)
        self._fit_small_table(self.iso_obs_table)

        # ── 下表：理论 vs 实测 ──
        self.iso_lbl_theo.setText(f"理论同位素 —— {cand['formula']}")
        rows = []
        for k in ("M", "M+1", "M+2", "M+3", "M+4"):
            t = theo.get(k)
            if t is None:
                continue
            o = obs.get(k)
            if o is None:
                rows.append((k, f"{t:.1f}%", "—", "—", False))
            else:
                ratio = o / t if t > 0 else 0
                bad = ((k == "M+1" and not (0.6 <= ratio <= 1.7)) or
                       (k == "M+2" and not (0.35 <= ratio <= 2.8)))
                rows.append((k, f"{t:.1f}%", f"{o:.1f}%",
                             f"{ratio:.2f}", bad))
        self.iso_theo_table.setRowCount(len(rows))
        for r, (k, tstr, ostr, rstr, bad) in enumerate(rows):
            for c, txt in enumerate((k, tstr, ostr, rstr)):
                cell = QTableWidgetItem(txt)
                cell.setTextAlignment(Qt.AlignCenter if c == 0
                                      else Qt.AlignRight | Qt.AlignVCenter)
                if c == 0:
                    cell.setFont(QFont(FONT_MONO, 9))
                if bad:
                    # 对不上的整行标橙 —— 一眼看出是哪个同位素峰否定它
                    cell.setForeground(QColor(C_LOW))
                self.iso_theo_table.setItem(r, c, cell)
        self._fit_small_table(self.iso_theo_table)

        # ── 结论行 ──
        if cand.get("iso_hard_fail"):
            self.iso_verdict.setText(
                "⚠ 这个分子式的理论同位素跟实测明显对不上（橙色那一行），"
                "所以它被排到了后面 —— 质量虽接近，但同位素否定了它。")
            self.iso_verdict.setStyleSheet(f"color:{C_LOW};")
        else:
            self.iso_verdict.setText(
                "✓ 理论同位素与实测吻合"
                "（M+1 在 0.6–1.7 倍、M+2 在 0.35–2.8 倍内）")
            self.iso_verdict.setStyleSheet(f"color:{C_HIGH};")

    def _render_ms2_for(self, cand):
        res = self.result or {}
        m2 = res.get("ms2")
        cname = cand["formula"]
        self.ms2_title.setText(f"二级谱碎片 vs {cname}")

        if not m2 or not m2.get("fragments"):
            self.ms2_table.setRowCount(0)
            self.ms2_plot.set_data([], {}, None)
            # 共隔离谱要单独说明：不是「没采到」，是采到了但混了别的离子
            if m2 and (m2.get("quality") or {}).get("clean") is False:
                why = "；".join((m2.get("quality") or {}).get("reasons") or [])
                self.ms2_title.setText(
                    f"二级谱 —— scan {m2.get('scan')} 是共隔离谱，未采用"
                )
                self.ms2_table.setRowCount(1)
                it = QTableWidgetItem(
                    f"DDA 隔离窗口里混进了别的母离子（{m2.get('note')}），"
                    f"它的碎片会误导判断，所以这次没有用二级谱。"
                    f"数据里也没找到更干净的谱。"
                )
                it.setForeground(QColor(C_MED))
                self.ms2_table.setItem(0, 0, it)
                self.ms2_table.setSpan(0, 0, 1, 5)
                return
            self.ms2_title.setText(
                "二级谱 —— 这次没有（这份数据里没采到该 m/z 的 MS2，或碎片太少）"
            )
            return

        # 用了干净谱时，把谱质量也标出来（让用户知道这个证据有多可靠）
        q = m2.get("quality") or {}
        if q.get("clean") and q.get("residual") is not None:
            self.ms2_title.setText(
                f"二级谱碎片 vs {cname}　"
                f"（scan {m2.get('scan')}，RT {m2.get('rt', 0):.2f} min，"
                f"母峰残留 {q.get('residual', 0):.0f}%）"
            )

        cm = cand.get("ms2") or {}
        detail = cm.get("detail") or []
        assign = cm.get("assign") or {}
        explain_map = {}
        for mzt, ok in detail:
            explain_map[round(mzt, 4)] = ok

        frags = m2["fragments"]
        max_i = max((i for _, i in frags), default=1) or 1
        mono = QFont(FONT_MONO, 9)

        # 谱图：棒状图用完整峰表（不是提纯后的碎片），这样用户看到的就是真实谱。
        # 画图时只标「能/不能解释」，但母离子和共隔离离子的峰也在图上 ——
        # 这是对的，因为仪器采到的就是这些。
        self.ms2_plot.set_data(
            m2.get("raw_peaks") or frags,
            explain_map,
            m2.get("precursor_mz"),
        )

        # ── 表格：整张谱全部列出，每行标角色 ──
        #  2026-12-22 泰哥：「碎片列表凭什么不能有母离子？说清楚就行。」
        #  所以不再过滤，parent_peak / isotope / coiso 都保留并注明。
        rows = m2.get("peak_rows") or [
            {"mz": mz, "intensity": i, "rel": i / max_i * 100,
             "role": "fragment", "note": ""}
            for mz, i in frags
        ]
        self.ms2_table.setRowCount(len(rows))

        role_text = {
            "fragment": ("碎片，参与打分", C_HIGH),
            "precursor": ("母离子（未打碎）", C_MED),
            "isotope": ("同位素峰", MUTED),
            "coiso": ("共隔离离子", C_LOW),
            "minor": ("未参与打分", MUTED),
        }

        for r, row in enumerate(rows):
            mz, inten, role = row["mz"], row["intensity"], row["role"]

            it0 = QTableWidgetItem(f"{mz:.4f}")
            it0.setFont(mono)
            self.ms2_table.setItem(r, 0, it0)

            # 强度：≥10% 取整，<10% 保留一位小数
            pct = row.get("rel", 0.0)
            it1 = QTableWidgetItem(f"{pct:.0f}" if pct >= 10 else f"{pct:.1f}")
            it1.setTextAlignment(Qt.AlignRight | Qt.AlignVCenter)
            if pct < 0.5:
                it1.setForeground(QColor(MUTED))
            self.ms2_table.setItem(r, 1, it1)

            # 解释列：能解释就写碎片离子式，解释不了写 ✗
            a = assign.get(round(mz, 4)) or {}
            it2 = QTableWidgetItem()
            if role in ("precursor", "coiso", "isotope"):
                it2.setText("—")
                it2.setForeground(QColor(MUTED))
            elif a.get("ok"):
                it2.setText(a.get("ion") or "✓")
                it2.setForeground(QColor(C_HIGH))
                it2.setFont(mono)
                tip = f"中性质量 {mz - (1.00728 if not a.get('radical') else 0):.4f}"
                if a.get("ppm") is not None:
                    tip += f"，偏差 {a['ppm']:+.1f} ppm"
                it2.setToolTip(tip)
            elif a:
                it2.setText("✗ 解释不了")
                it2.setForeground(QColor(C_LOW))
                it2.setToolTip(
                    "这个 m/z 找不到任何一个「母式的子式 + 合理中性丢失」的组合。\n"
                    "可能是：① 共隔离进来的别的离子的碎片；"
                    "② 母式不对；③ 质量偏差超出容差。"
                )
            else:
                it2.setText("—")
                it2.setForeground(QColor(MUTED))
            it2.setTextAlignment(Qt.AlignCenter)
            self.ms2_table.setItem(r, 2, it2)

            # 中性丢失列
            it3 = QTableWidgetItem(a.get("loss") or ("—" if not a.get("ok") else "—"))
            it3.setTextAlignment(Qt.AlignCenter)
            it3.setFont(mono)
            if a.get("ok") and a.get("loss"):
                it3.setToolTip(f"丢掉 {a['loss']}（{a.get('loss_mass', 0):.3f} Da）")
            else:
                it3.setForeground(QColor(MUTED))
            self.ms2_table.setItem(r, 3, it3)

            # 角色说明列
            label, col = role_text.get(role, ("—", MUTED))
            txt = label
            if row.get("note"):
                txt = f"{label} · {row['note']}"
            it4 = QTableWidgetItem(txt)
            it4.setForeground(QColor(col))
            it4.setToolTip(row.get("note") or label)
            self.ms2_table.setItem(r, 4, it4)

        # 填完统一刷对齐（同主表/候选表）
        self._apply_col_aligns(self.ms2_table)

        if cm:
            n = cm.get("n_frags", 0)
            e = cm.get("n_explained", 0)
            nr = cm.get("null_rate", 0) * 100
            enr = cm.get("enrichment", 0)
            if not cm.get("useful", True):
                suffix = "（这个分子式什么都能解释，碎片对它没有区分力，不能当支持证据）"
            else:
                suffix = f"　随机质量可解释率 {nr:.0f}%，超出量 {enr:.2f}"
            n_extra = len(rows) - n
            extra = (f"　（整张谱共 {len(rows)} 个峰，其中 {n} 个碎片参与打分，"
                     f"其余 {n_extra} 个是母离子/同位素/共隔离离子）"
                     if n_extra > 0 else "")
            self.ms2_title.setText(
                f"二级谱 vs {cname} —— {e}/{n} 能解释{suffix}{extra}"
            )

    def _render_adducts(self, res):
        alts = res.get("adduct_alternatives") or []
        self.adduct_table.setRowCount(len(alts))
        mono = QFont(FONT_MONO, 9)
        for r, a in enumerate(alts):
            self.adduct_table.setItem(r, 0, QTableWidgetItem(a["adduct"]))
            it1 = QTableWidgetItem(f"{a['neutral_mass']:.4f}")
            it1.setFont(mono)
            it1.setTextAlignment(Qt.AlignRight | Qt.AlignVCenter)
            self.adduct_table.setItem(r, 1, it1)
            it2 = QTableWidgetItem(str(a["n_candidates"]))
            it2.setTextAlignment(Qt.AlignCenter)
            self.adduct_table.setItem(r, 2, it2)
            it3 = QTableWidgetItem(a.get("top_formula") or "—")
            it3.setFont(mono)
            self.adduct_table.setItem(r, 3, it3)
            self.adduct_table.setItem(r, 4, QTableWidgetItem(a.get("description", "")))

    def _render_warnings(self, warns):
        if not warns:
            self.warn_box.hide()
            return
        self.warn_box.show()
        self.warn_body.setText("\n\n".join(f"· {w}" for w in warns))
        fit_wrapped(self.warn_body)

    def _show_empty_state(self):
        """空态：还没分析时，结论卡片要有话说，不能只躺一个「—」。"""
        self.rel_badge.setText("待分析")
        self.rel_badge.setStyleSheet(
            f"background:#e2e8f0; color:{MUTED}; border-radius:9px;"
            f" padding:3px 12px; font-weight:700; font-size:8.5pt;"
        )
        self.top_formula.setText("—")
        self.top_formula.setStyleSheet(
            f"font-family:'{FONT_MONO}'; font-size:22pt; font-weight:700;"
            f" color:#cbd5e1;"
        )
        self.top_conf.setText("在上面填入 m/z，选 POS/NEG，按回车")
        self.score_board.set_grade(None)
        self.rel_note.setText(
            "有 .raw / .mzXML 就选上 —— 程序会自动提同位素峰和二级谱，"
            "结果会可靠得多。没有文件也能算，但质量大时基本没法判断。"
        )
        fit_wrapped(self.rel_note)

    def _set_status(self, msg):
        self.status.setText(msg)


def _selftest() -> int:
    """--selftest：检查这份安装是不是完整的。返回 0 表示全部通过。

    🚨 为什么需要这个（2026-12-24 打包时加的）
    ======================================
    打包后「窗口能开」不等于「功能能用」。Qt 的 DLL 是惰性加载的 ——
    缺了 Qt6Pdf.dll 也要等到用户点导出 PDF 才崩。同理，data/ 目录
    缺了 compounds.json.gz，要等分析完想查化合物名时才报错。

    所以自检要做的是**把每条数据链路都摸一遍**，而不是只看能不能 import：
      ① 数据处理：能不能真的加载化合物库（需要 data/ 里的文件）
      ② 计算：能不能跑一次完整的分子式枚举 + 评分
      ③ 界面：能不能构造主窗口（需要 Qt 的平台插件）

    用户在命令行跑 `MolPredict.exe --selftest` 就能知道装得对不对。
    """
    import traceback
    fails = []

    def check(name, fn):
        try:
            detail = fn()
            print(f"  [OK]   {name}" + (f"　{detail}" if detail else ""))
        except Exception as e:
            print(f"  [失败] {name}：{e}")
            traceback.print_exc()
            fails.append(name)

    print("MolPredict 自检")
    print("=" * 56)

    # ---- ① 数据文件 ----
    print("\n[1/4] 数据文件")

    def _t_db():
        import compound_name as cn
        db = cn._load()
        # ⚠️ _load() 内部有 try/except 兜底，读失败会返回 {} 而不抛异常
        # 所以这里必须**自己检查空库**，否则数据缺了自检照样报 OK
        if not db:
            raise RuntimeError(
                f"化合物库是空的，data/ 目录可能缺失（找的是 {cn._DATA}）"
            )
        return f"化合物库 {len(db)} 条"
    check("化合物库加载", _t_db)

    def _t_zh():
        import compound_name as cn
        cn._load_zh()
        return "中文名表加载"
    check("中文名表加载", _t_zh)

    def _t_contam():
        """干扰物库能否加载，且能真查到一个已知离子。

        🚨 为什么必须在自检里查一次（2026-12-24）
        --------------------------------------
        这个文件**漏打进包里时不会报任何错**：走的是
        `raw.get("contaminants") or []`，读不到就是空列表，
        「干扰查询」页空白、污染诊断的库匹配全部失效 ——
        但界面看起来完全正常，用户只会以为"库里没这个离子"。

        所以这里不只检查文件存在，还要**实际查一条**：
        149.0233（邻苯二甲酸酐）是最常见的干扰之一，查不到
        就说明库没生效。
        """
        import contaminant as cm
        info = cm.info()
        n = info.get("count") or 0
        if n < 500:
            raise RuntimeError(
                f"干扰物库只有 {n} 条（应 ≥500），"
                f"data/contaminants.json.gz 可能没打进包里")
        hits = cm.match_mz(149.0233, tol_ppm=20, mode="POS")
        if not hits:
            raise RuntimeError(
                f"库有 {n} 条，但查不到 149.0233（邻苯二甲酸酐）—— "
                f"索引或数据损坏")
        return f"干扰物库 {n} 条，查到 {hits[0]['name'][:24]}"
    check("干扰物库加载", _t_contam)

    # ---- ② 计算链路 ----
    print("\n[2/4] 计算链路")

    def _t_enum():
        import core
        rows = core.enumerate_formulas(181.0739, ppm=5.0)
        if not rows:
            raise RuntimeError("一个候选都没枚举出来")
        return f"{len(rows)} 个候选，Top1 {rows[0]['formula']}"
    check("分子式枚举", _t_enum)

    def _t_grade():
        import solve
        # ⚠️ 同位素观测值必须是**真实数据**（2026-12-24）
        # 317.0564 在 QC-1_POS.mzXML 里的实测值是 M+1=10.98%、M+2=1.77%。
        # 我第一版随手写了 10.3 / 1.4，结果评分只有 25 分 ——
        # 自检本身没问题，但这行输出会让用户以为软件算错了。
        # 用真实值跑出来是 64 分，跟正常使用时的结果对得上。
        res = solve.solve(317.0564, "POS", "[M+H]+", ppm=5.0,
                          observed_m1=10.98, observed_m2=1.77)
        g = solve.grade_result(res)
        if not g.get("available"):
            raise RuntimeError("评分没算出来")
        if res.get("top_formula") != "C10H14N4O4P2":
            raise RuntimeError(
                f"Top1 应该是 C10H14N4O4P2，实际 {res.get('top_formula')}"
            )
        # 自检走的是「手填同位素、无二级谱」路径，只有两项证据，
        # 所以分数会封顶在 84。这不是 bug —— 同一份数据走文件路径
        # （多一项二级谱，该项 48 分）会得 64 分，更低。
        # 多一项弱证据反而压低总分，正是「短板优先」的设计意图。
        return f"{res.get('top_formula')} {g['total']} 分（手填同位素，两项证据）"
    check("推断 + 评分", _t_grade)

    def _t_pollution():
        """污染判定能否真的跑起来、四类判据是否都还分得开。

        🚨 为什么必须查（2026-12-24）
        --------------------------
        pollution.py 是纯计算模块，**坏了不会报错**：判据里某个门槛
        写错、或者某一类分支被误删，程序照常跑、界面照常显示，只是
        结论变成错的。这种失效靠「能不能 import」完全查不出来。

        上一版就吃过这个亏的反面：自检只测了老两类判据，
        梯度跟随型是后来加的、不在自检里，打包版出现过
        「自检全过但功能失效」。

        所以这里调 pollution._selftest()，它内部造了四类 EIC：
            污染型 / 真实型 / 梯度跟随型 / 全RT响应型
        并且**成对**验证了「全RT抓得到」和「噪底挡得住」——
        后者若失效，真实代谢物会被大面积误判成污染。
        """
        import pollution as _pl
        return _pl._selftest()
    check("污染判定（四类判据）", _t_pollution)

    # ---- ③ 外部依赖：.raw 转换 ----
    # 🚨 加这一段的原因（2026-12-24 泰哥实测报错后才补的）
    # 自检原来完全不碰 .raw，于是「打包版读 .raw 报错」这个 bug
    # 一路漏到了用户手上。msconvert 是外部程序，PyInstaller 管不到，
    # 调用方式错了只能靠真的验一次才能发现。
    #
    # 注意这里**检查命令构造**而不是真的去转换：安装包里不带 .raw 样本，
    # 用户机器上也不一定装了 msconvert。但命令构造错了（本次 bug 就是
    # 把 ".mzXML" 当裸参数传）是可以静态查出来的 —— 只要验证
    # 「输出格式是 -- 开头的开关」「找产物的扩展名和开关一致」这两条。
    print("\n[3/4] 外部依赖（可选）")

    def _t_msconv():
        import spectra
        import os as _os
        import tempfile
        tmp = _os.path.join(tempfile.gettempdir(), "_mp_selftest")
        cmd = spectra.build_msconvert_cmd("msconvert.exe", "in.raw", tmp)

        # ① 必须有输出格式开关，且必须是 -- 开头
        flags = [c for c in cmd if c in ("--mzML", "--mzXML", "--mz5")]
        if not flags:
            raise RuntimeError(
                "msconvert 命令里没有输出格式开关（--mzML/--mzXML）。"
                "把扩展名当裸参数传会被 msconvert 忽略，静默走默认格式，"
                f"然后按错误扩展名找产物就会报「找不到」。当前：{cmd}"
            )

        # ② 开关和找产物的扩展名必须对得上
        #    （这次 bug 的另一半：产出 mzML 却按 mzXML 找）
        flag = flags[0]
        want = {"--mzML": ".mzML", "--mzXML": ".mzXML", "--mz5": ".mz5"}[flag]
        if want != spectra.MS_OUT_EXT:
            raise RuntimeError(
                f"格式开关是 {flag}（产出 {want}），"
                f"但代码按 {spectra.MS_OUT_EXT} 找产物 —— 必然找不到"
            )

        exe = spectra.find_msconvert()
        if not exe:
            return (
                f"命令构造正确（{flag}）；未安装 ProteoWizard"
                "（只在读 .raw/.wiff 时需要，不影响 mzXML/mzML）"
            )
        return f"命令构造正确（{flag}），msconvert 已安装：{exe}"

    check("msconvert（.raw 转换）", _t_msconv)

    def _t_convert_cache():
        """检查转换缓存与进度解析（2026-12-24 加）。

        为什么要查这两条：
          ① 缓存逻辑一错，就会退化成「每次分析都重转一遍」—— 用户不会报错，
             只会觉得这软件慢，然后不用了。这种退化没法靠崩溃发现。
          ② 进度解析依赖 msconvert 的输出格式（`writing spectra: 1/9254`）。
             换个版本输出措辞变了，进度条会永远停在 0%，看着像死掉。

        ⚠️ 样本文件必须用「打包后也一定存在」的东西（2026-12-24 打包实测）
        ------------------------------------------------------------------
        第一版拿源文件 app.py / spectra.py 当样本，源码跑没问题，
        打包后 `_internal/app.py` 根本不存在 —— 自检直接报
        FileNotFoundError，两项失败。自检本身成了坏的那一环。

        改用 sys.executable（就是 MolPredict.exe 自己）：任何情况下都在，
        而且大小、mtime 都稳定，正好用来验「目录名是否可复现」。
        """
        import spectra

        sample_a = sys.executable or __file__
        sample_b = os.path.join(os.path.dirname(sample_a), "_mp_probe_b")
        # 第二个样本只用来验「不同文件 → 不同目录」，不需要真实存在，
        # 但 _convert_dir_for 会 stat 它，所以造一个临时文件
        tmp_created = False
        if not os.path.exists(sample_b):
            try:
                with open(sample_b, "wb") as f:
                    f.write(b"x")
                tmp_created = True
            except OSError:
                sample_b = sample_a + ".probe"
                with open(sample_b, "wb") as f:
                    f.write(b"x")
                tmp_created = True

        try:
            # ① 同一文件两次调用必须给出同一个目录（否则缓存永远不命中）
            d1 = spectra.default_convert_dir(sample_a)
            d2 = spectra.default_convert_dir(sample_a)
            if d1 != d2:
                raise RuntimeError(
                    f"同一个源文件的默认输出目录不稳定：\n  {d1}\n  {d2}\n"
                    f"不稳定就意味着缓存永远命中不了，每次都重转。"
                )
            # ② 不同源文件必须落在不同目录（否则同名 raw 会互相覆盖）
            d3 = spectra.default_convert_dir(sample_b)
            if d1 == d3:
                raise RuntimeError("不同源文件算出了同一个输出目录，同名文件会互相覆盖")
        finally:
            if tmp_created:
                try:
                    os.remove(sample_b)
                except OSError:
                    pass

        # ③ 进度行解析
        got = spectra._parse_progress_line("writing spectra: 4630/9254")
        if not got or abs(got[0] - 0.9 * 4630 / 9254) > 1e-6:
            raise RuntimeError(f"进度行解析不对：{got}")
        if spectra._parse_progress_line("format: mzML") is not None:
            raise RuntimeError("非进度行被误判成进度了")

        info = spectra.convert_cache_info()
        return (f"缓存目录稳定；进度解析正常；当前缓存 "
                f"{info['count']} 项 {info['size_mb']} MB")

    check("转换缓存与进度", _t_convert_cache)

    # ---- ④ 界面 ----
    print("\n[4/4] 界面")

    def _t_window():
        w = MainWindow()
        w.resize(1000, 700)
        # 必须真正绘制一次 —— 只构造不绘制，缺字体/缺插件都发现不了
        pix = w.grab()
        w.close()
        if pix.isNull():
            raise RuntimeError("窗口渲染出来是空图")
        return f"渲染 {pix.width()}×{pix.height()}"
    check("主窗口渲染", _t_window)

    def _t_convert_dialogs():
        """确认框和进度框必须能构造 + 绘制（2026-12-24）。

        这两个窗口是纯新增的，自检不摸它们的话，打包后才发现「选 .raw
        一按就崩」就太晚了 —— 比如 Qt 的 QCheckBox/QProgressBar 插件
        没被打进去，只有真的建一个窗口才暴露。

        ⚠️ 源文件用 sys.executable 而不是 app.py（2026-12-24 打包实测）
        源码版的 app.py 在打包后不存在，第一版自检因此直接失败。
        """
        raw = sys.executable or __file__
        d = RawConvertDialog(raw)
        d.resize(620, 320)
        if d.grab().isNull():
            raise RuntimeError("确认对话框渲染为空")

        p = ConvertProgressDialog(raw)
        p.resize(520, 180)
        p.on_tick(0.42, "正在转换质谱图 1,000 / 9,254")
        if p.grab().isNull():
            raise RuntimeError("进度对话框渲染为空")

        # 进度条真的动了没有 —— 光渲染不空不代表值传进去了
        if p.bar.value() <= 0:
            raise RuntimeError(
                f"进度回调没生效：给了 42%，进度条还是 {p.bar.value()}/1000"
            )
        d.close()
        p.close()
        return "确认框 / 进度框均可渲染，进度值生效"

    check("转换对话框", _t_convert_dialogs)

    # ---- 汇总 ----
    print("\n" + "=" * 56)
    if fails:
        print(f"自检未通过：{len(fails)} 项失败 —— {'、'.join(fails)}")
        print("如果是数据文件缺失，检查 MolPredict.exe 同级的 data/ 目录。")
        return 1
    print("自检全部通过，这份安装是完整的。")
    return 0


def _cli_convert(path: str) -> int:
    """命令行转换。返回 0 成功，1 失败。"""
    import spectra

    if not os.path.exists(path):
        print(f"文件不存在：{path}")
        return 1

    ext = os.path.splitext(path)[1].lower()
    print(f"源文件：{path}")
    print(f"大小：{_fmt_size(os.path.getsize(path))}")

    if ext not in CONVERT_EXT:
        cached = spectra.cached_readable(path)
        if cached:
            print(f"这个格式不需要转换：{cached}")
            return 0
        print(f"不支持的格式：{ext}")
        return 1

    t0 = time.monotonic()
    last = [""]

    def prog(frac, text):
        if frac is None:
            print(f"  {text}")
        elif text != last[0]:
            last[0] = text
            print(f"  {frac * 100:5.1f}%  {text}")

    try:
        out = spectra.ensure_readable(path, progress=prog)
    except spectra.SpectrumUnavailableError as e:
        print(f"\n转换失败：{e}")
        return 1

    dt = time.monotonic() - t0
    print(f"\n转换完成：{out}")
    print(f"耗时 {dt:.1f} 秒，产物 {_fmt_size(os.path.getsize(out))}")
    if dt < 1.0:
        print("（命中了上次的转换缓存，没有重复转换）")
    return 0


def main():
    # --selftest：命令行自检，不开窗口（2026-12-24）
    # 放在 QApplication 之前判断，避免无显示环境下连自检都跑不了
    if "--selftest" in sys.argv:
        # 自检要在没有窗口的情况下也能跑，所以用 offscreen 平台
        os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
        app = QApplication(sys.argv)
        sys.exit(_selftest())

    if "--convert" in sys.argv:
        # --convert <文件>：命令行预转换（2026-12-24）
        #
        # 两个用途：
        #   ① 验证打包版真的能调 msconvert —— 这是自检做不到的，
        #      自检只能静态查命令构造，真转换需要样本和一个装了
        #      ProteoWizard 的机器。
        #   ② 用户手上有一批 .raw 要处理时，可以先在命令行转好，
        #      省得在界面里一个个点。转换结果和界面共用同一份缓存，
        #      转完再打开界面选同一个文件就是秒开。
        i = sys.argv.index("--convert")
        if i + 1 >= len(sys.argv):
            print("用法：MolPredict.exe --convert <质谱文件>")
            sys.exit(2)
        sys.exit(_cli_convert(sys.argv[i + 1]))

    # ⚠️ 高分屏缩放：Qt6 默认就开着，不要再设 AA_UseHighDpiPixmaps
    #    那个枚举在 Qt6 已废弃，设了只会刷一条 DeprecationWarning。
    app = QApplication(sys.argv)
    app.setApplicationName("MolPredict")

    # 中文字体兜底（万一没有微软雅黑）
    families = set(QFontDatabase.families())
    global FONT_UI
    for cand in ("Microsoft YaHei UI", "Microsoft YaHei", "微软雅黑",
                 "PingFang SC", "Noto Sans CJK SC"):
        if cand in families:
            FONT_UI = cand
            break

    w = MainWindow()
    w.show()

    # 启动后顺手清掉转换缓存里的垃圾（后台跑，不挡界面）
    # 主要清两类：① 旧版本留下的 s005_* 随机目录（实测累积 38 个 / 2470 MB）
    # ② 超过 7 天没碰过的转换产物
    _sweep_convert_cache()

    sys.exit(app.exec())


def _sweep_convert_cache():
    """后台清理转换缓存。失败无所谓，不能影响启动。"""
    import threading

    def _job():
        try:
            import spectra
            info = spectra.cleanup_convert_cache(keep_days=7)
            if info["removed"]:
                print(f"[convert] 清理了 {info['removed']} 个过期目录，"
                      f"释放 {info['freed_mb']} MB")
        except Exception:
            pass

    t = threading.Thread(target=_job, daemon=True)
    t.start()


if __name__ == "__main__":
    main()
