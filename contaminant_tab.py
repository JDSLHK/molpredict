"""「干扰查询」标签页：查一个 m/z 或关键词，看是不是已知污染物。

为什么单独一个模块
================
app.py 已经 200KB 了。这个页面有搜索逻辑、表格填充、系列提示、
双击回填等一堆东西，全塞进去会让本来就很长的文件彻底无法维护。
把它做成独立 Widget，主窗口只负责挂上去和接信号。

设计取向
========
查干扰是「查字典」的动作，不是「做分析」。所以：

- 打开就能用，不依赖有没有选文件、有没有做过分析
- 一个输入框搞定：填数字查 m/z，填文字查名称
- 结果一行一个可能归属，**不合并、不挑一个当答案**
  （391.2843 就是 DEHP/DOP/DIOP/DNOP 四种同分异构体，分不开）
- 双击任意一行，把这个 m/z 填回主输入框，省去手抄
"""
from __future__ import annotations

import os

from PySide6.QtCore import Qt, Signal
from PySide6.QtGui import QColor
from PySide6.QtWidgets import (
    QWidget, QVBoxLayout, QHBoxLayout, QLabel, QLineEdit, QPushButton,
    QComboBox, QTableWidget, QTableWidgetItem, QHeaderView, QFrame,
    QAbstractItemView, QTextEdit, QCheckBox,
)

import contaminant as C


def _fmt_mz(v: float) -> str:
    return f"{v:.4f}"


def _fmt_ppm(v: float) -> str:
    if abs(v) < 0.005:
        return "0.00"
    return f"{v:+.2f}"


class ContaminantTab(QWidget):
    """干扰查询页。

    信号
    ----
    mz_picked(float)
        用户双击某行，想把这个 m/z 拿去分析。主窗口接住后填进输入框。
    """

    mz_picked = Signal(float)

    # 表格列定义：(标题, 宽度, 是否拉伸)
    COLS = [
        ("m/z", 92, False),
        ("偏差 ppm", 76, False),
        ("离子", 88, False),
        ("中性分子式", 104, False),
        ("可能是什么", 240, True),
        ("来源", 74, False),
        ("类别", 116, False),
    ]

    def __init__(self, parent=None):
        super().__init__(parent)
        self._rows: list[dict] = []
        self._build()

    # ---------------- UI ----------------
    def _build(self):
        v = QVBoxLayout(self)
        v.setContentsMargins(10, 10, 10, 10)
        v.setSpacing(8)

        # ── 搜索行 ──
        bar = QHBoxLayout()
        bar.setSpacing(8)

        self.keyword = QLineEdit()
        self.keyword.setObjectName("mzEdit")
        self.keyword.setPlaceholderText("填 m/z（例 391.2843），或填名称（例 phthalate、PEG）")
        self.keyword.setMinimumWidth(300)
        self.keyword.returnPressed.connect(self.do_search)
        bar.addWidget(self.keyword, 1)

        self.cat_box = QComboBox()
        self.cat_box.setMinimumWidth(150)
        self.cat_box.addItem("全部类别", "")
        for cat, n in C.categories():
            self.cat_box.addItem(f"{C.category_label(cat)}（{n}）", cat)
        self.cat_box.currentIndexChanged.connect(self._on_cat_changed)
        bar.addWidget(self.cat_box)

        self.btn = QPushButton("查询")
        self.btn.setObjectName("goBtn")
        self.btn.clicked.connect(self.do_search)
        bar.addWidget(self.btn)

        v.addLayout(bar)

        # ── 第二行：容差 + 选项 ──
        opt = QHBoxLayout()
        opt.setSpacing(8)
        lab = QLabel("质量容差")
        lab.setObjectName("dlgKey")
        opt.addWidget(lab)

        self.tol = QComboBox()
        for text, ppm in (("5 ppm", 5.0), ("10 ppm（默认）", 10.0),
                          ("20 ppm", 20.0), ("50 ppm", 50.0)):
            self.tol.addItem(text, ppm)
        self.tol.setCurrentIndex(1)
        self.tol.setFixedWidth(120)
        opt.addWidget(self.tol)

        self.chk_peptide = QCheckBox("包含肽段/蛋白污染")
        self.chk_peptide.setObjectName("dlgCheck")
        self.chk_peptide.setToolTip(
            "库里有两百多条角蛋白、胰蛋白酶肽段。\n"
            "做小分子样品时用不上，勾上反而会把真正的答案埋掉，所以默认不显示。")
        self.chk_peptide.stateChanged.connect(lambda _: self.do_search())
        opt.addWidget(self.chk_peptide)

        opt.addStretch(1)

        self.hint = QLabel("")
        self.hint.setObjectName("hint")
        opt.addWidget(self.hint)
        v.addLayout(opt)

        # ── 命中提示条（绿/蓝/黄，按判定结果上色）──
        self.banner = QLabel("")
        self.banner.setObjectName("dlgInfo")
        self.banner.setWordWrap(True)
        self.banner.hide()
        v.addWidget(self.banner)

        # ── 结果表 ──
        self.table = QTableWidget(0, len(self.COLS))
        self.table.setHorizontalHeaderLabels([c[0] for c in self.COLS])
        self.table.verticalHeader().setVisible(False)
        self.table.setSelectionBehavior(QAbstractItemView.SelectRows)
        self.table.setSelectionMode(QAbstractItemView.SingleSelection)
        self.table.setEditTriggers(QAbstractItemView.NoEditTriggers)
        self.table.setAlternatingRowColors(True)
        self.table.setShowGrid(False)
        self.table.setSortingEnabled(False)
        self.table.itemDoubleClicked.connect(self._on_double_click)

        hh = self.table.horizontalHeader()
        for i, (_, w, stretch) in enumerate(self.COLS):
            if stretch:
                hh.setSectionResizeMode(i, QHeaderView.Stretch)
            else:
                hh.setSectionResizeMode(i, QHeaderView.Fixed)
                self.table.setColumnWidth(i, w)
        v.addWidget(self.table, 1)

        # ── 底部：出处说明 ──
        self.src_note = QLabel("")
        self.src_note.setObjectName("hint")
        self.src_note.setWordWrap(True)
        v.addWidget(self.src_note)

        info = C.info()
        if info["count"]:
            self.src_note.setText(
                f"库内 {info['count']} 条，来源：{info['source'][:110]}…　"
                f"双击任意一行可把这个 m/z 拿去分析。")
        else:
            self.src_note.setText(
                "干扰物库未加载（data/contaminants.json.gz 缺失）。"
                "可以运行 build_contaminants.py 重新生成。")

    # ---------------- 搜索 ----------------
    def _is_number(self, text: str):
        try:
            return float(text)
        except ValueError:
            return None

    def do_search(self):
        kw = self.keyword.text().strip()
        cat = self.cat_box.currentData()

        # ① 空输入 + 选了类别 → 列出该类别全部
        if not kw:
            if cat:
                self._show(C.match_category(cat), f"类别「{C.category_label(cat)}」")
            else:
                self._show([], "")
                self.hint.setText("填一个 m/z 或名称开始查，或选一个类别浏览。")
            return

        mz = self._is_number(kw)
        tol = self.tol.currentData()

        # ② 数字 → 查 m/z
        if mz is not None and mz > 0:
            include = ("small", "polymer")
            if self.chk_peptide.isChecked():
                include = ("small", "polymer", "peptide")
            hits = C.match_mz(mz, tol_ppm=tol, include=include)
            series = self._find_series_for(mz, hits)
            self._show(hits, f"m/z {mz:.4f}")
            self._render_banner(mz, hits, series)
            return

        # ③ 文字 → 查名称
        hits = C.match_text(kw)
        if cat:
            hits = [h for h in hits if h.get("category") == cat]
        self._show(hits, f"「{kw}」")
        self.banner.hide()

    def _find_series_for(self, mz: float, hits: list[dict]) -> list[dict]:
        """库内的等差系列判断。

        ⚠️ 这里只做**库内**判断，服务于「这个 m/z 是某个系列的一节」。
           真正的样品级系列识别（从 EIC 里找）在 pollution.diagnose 里做，
           需要加载整份质谱数据，不该在这个纯查库的页面上跑。
        """
        if not hits:
            return []
        # 用库里同类别、同加合物的条目，看是否能构成等差
        cat = hits[0].get("category")
        if cat not in ("polymer", "plasticizer"):
            return []
        tol = self.tol.currentData()
        same = [h["mz"] for h in C.match_category(cat)
                if h.get("ion") == hits[0].get("ion")]
        if len(same) < 4:
            return []
        ser = C.find_series(same, tol_da=max(0.01, mz * tol / 1e6))
        return [s for s in ser if any(abs(m - mz) < 0.05 for m in s["members"])]

    def _on_cat_changed(self, _):
        # 选了类别但输入框是空的 → 直接浏览该类别
        if not self.keyword.text().strip():
            self.do_search()

    # ---------------- 渲染 ----------------
    def _show(self, rows: list[dict], what: str):
        self._rows = rows
        self.table.setRowCount(0)
        self.table.setRowCount(len(rows))

        for r, d in enumerate(rows):
            alts = d.get("alts") or []
            # 「可能是什么」：主名称 + 同分异构体别名的简写
            name = d.get("name", "") or "（未命名）"
            if len(alts) > 1:
                extra = []
                for a in alts[1:]:
                    short = a.split("·")[0].strip()
                    if short and short != name and short not in extra:
                        extra.append(short)
                if extra:
                    name += "　/　" + "、".join(extra[:3])
                    if len(extra) > 3:
                        name += f" 等 {len(extra)} 种"

            cells = [
                _fmt_mz(d["mz"]),
                _fmt_ppm(d.get("ppm", 0.0)) if "ppm" in d else "",
                d.get("ion", ""),
                d.get("formula", ""),
                name,
                "、".join((d.get("sources") or [])[:2]) or d.get("source", ""),
                C.category_label(d.get("category", "")),
            ]
            for c, text in enumerate(cells):
                it = QTableWidgetItem(str(text))
                if c in (0, 1):
                    it.setTextAlignment(Qt.AlignRight | Qt.AlignVCenter)
                elif c == 2:
                    it.setTextAlignment(Qt.AlignCenter)
                self.table.setItem(r, c, it)

            # 主名称太长时，完整信息放 tooltip
            full = [name]
            if d.get("origin"):
                full.append("来源：" + d["origin"])
            if len(alts) > 1:
                full.append("同质量数的归属：\n  " + "\n  ".join(alts))
            self.table.item(r, 4).setToolTip("\n".join(full))

            # 高偏差的 ppm 标黄，提醒不可靠
            ppm = d.get("ppm")
            if ppm is not None and abs(ppm) > self.tol.currentData() * 0.6:
                self.table.item(r, 1).setForeground(QColor("#b45309"))

        if rows:
            self.hint.setText(f"{what}：命中 {len(rows)} 条")
        else:
            self.hint.setText(
                f"{what}：库里没有对得上的条目"
                + ("（试试放宽容差）" if what.startswith("m/z") else ""))

    def _render_banner(self, mz: float, hits: list[dict], series: list[dict]):
        """顶部的结论条：告诉用户「这个 m/z 大概是什么性质」。"""
        if not hits and not series:
            self.banner.hide()
            return

        if hits:
            d = hits[0]
            cat = C.category_label(d.get("category", ""))
            name = d.get("name", "")
            n_alt = len(d.get("alts") or [])
            txt = (f"这个 m/z 和已知污染物对得上：<b>{name}</b>"
                   f"（{cat}）")
            if n_alt > 1:
                txt += f"，同一质量数下还有 {n_alt - 1} 种可能的归属"
            txt += f"。<br>常见来源：{d.get('origin', '未知')}"
            self.banner.setObjectName("dlgWarn")
        else:
            txt = "库里没有对得上的条目。"
            self.banner.setObjectName("dlgInfo")

        if series:
            s = series[0]
            txt += (f"<br>另外，这是<b>间隔 {s['delta']:.4f} 的等差系列</b>"
                    f"（库里共 {s['n']} 节），聚合物污染常见这种规律。")

        self.banner.setText(txt)
        self.banner.setToolTip(
            "\n".join(f"{a}" for a in (hits[0].get("alts") or [])) if hits else "")
        # 换 objectName 之后必须重新 polish，否则 QSS 不重新应用
        self.banner.style().unpolish(self.banner)
        self.banner.style().polish(self.banner)
        self.banner.show()

    # ---------------- 交互 ----------------
    def _on_double_click(self, item):
        r = item.row()
        if 0 <= r < len(self._rows):
            try:
                mz = float(self._rows[r]["mz"])
            except (TypeError, ValueError):
                return
            self.mz_picked.emit(mz)

    def focus_search(self, mz: float | None = None):
        """外部调用：跳到这一页并预填 m/z。"""
        if mz is not None:
            self.keyword.setText(f"{mz:.4f}")
            self.do_search()
        self.keyword.setFocus()
        self.keyword.selectAll()
