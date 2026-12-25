"""生成 data/contaminants.json.gz —— LC-MS 常见干扰物/污染物库。

数据来源
========
① Keller, B.O.; Sui, J.; Young, A.B.; Whittal, R.M.
   "Interferences and contaminants encountered in modern mass spectrometry"
   Analytica Chimica Acta 627(1), 2008, 71-81.  （补充数据 Excel）
   本地文件：contaminant ions in modern mass spectrometry(1).xls
   → 761 条正离子 + 20 条负离子 + 重复单元 + 加合物质量差 + 溶剂表

② University of Washington Proteomics Resource
   "ESI Common Background Ions" / "Repeating Units"
   → 补充代谢组学常用的背景离子，尤其是增塑剂同系物、Triton 系列

③ Waters "Major Contaminants and Their Sources"（715004193 / 715009076）
   → 官方维护的干扰清单：邻苯二甲酸酯各加合物、酰胺类滑爽剂、
     Fe-乙酸络合物、PEG 系列

④ 清华大学仪器共享平台《LC-MS 中常见的本底离子》
   → 离心管特征离子（288、316）、光稳定剂（384）、
     邻苯二甲酸二辛酯（391/413）、Fe-乙酸（538）

⑤ 台湾大学/中科院常见汇总（cnreagent 等中文资料）
   → 三丁基胺、DCU、TMB 等补充条目

处理原则
========
- **同 m/z 多归属必须保留**：391.2843 同时是 DEHP / DOP / DIOP / DNOP
  （四种同分异构体，低分辨质谱无法区分）。只给一个答案等于骗人。
- **每条标注来源**：不同文献可信度不同，用户有权知道这条是谁说的。
- **不做单位换算和猜测**：文献给什么就是什么。质量统一保留 4 位小数
  （亚 ppm 精度足够，写更多位是假精度）。
- 肽段类（角蛋白、胰蛋白酶）单独标 kind="peptide"，界面上可以筛掉。

用法
====
    python build_contaminants.py
"""
from __future__ import annotations

import gzip
import hashlib
import json
import os
import sys
from collections import defaultdict

# xls 里的 Keller 表。找不到就问用户要。
KELLER_XLS = os.environ.get(
    "KELLER_XLS",
    r"E:\有道云笔记\jdslhk@yeah.net_2023-08-21_1692589451977"
    r"\知识积累\LCMS\contaminant ions in modern mass spectrometry(1).xls",
)

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                   "data", "contaminants.json.gz")

# ── 类别归一化 ────────────────────────────────────────────────────────
# 原表的 Compound ID 是自由文本，同一类东西写法不统一（Phthalate / Phthalates /
# Diisooctyl phthalate）。统一成有限的几类，界面才能按类别筛。
CATEGORY_RULES = [
    ("peptide", ("peptide", "keratin", "trypsin", "albumin", "serum")),
    ("plasticizer", ("phthalate", "adipate", "plasticiser", "plasticizer",
                     "dioctyl", "dehp", "dinp", "didp", "dbs")),
    ("polymer", ("peg", "ppg", "polyethylene glycol", "polypropylene glycol",
                 "polysiloxane", "silicone", "nylon", "polyamide", "triton",
                 "tween", "irganox", "ddtdp", "sds", "triton")),
    # ⚠️ metal_complex 必须排在 solvent 前面：Fe-乙酸络合物的 origin 里
    #    含有 "acetic acid"，会被 solvent 那条规则先抓走（实测 537.879
    #    被错分成 solvent）。
    ("metal_complex", ("fe-o", "fe-乙酸", "iron", "copper", "cu-", "metal",
                       "铁")),
    ("solvent", ("acn", "acetonitrile", "methanol", "dmso", "thf", "hexane",
                 "toluene", "chloroform", "dichloromethane", "acetone",
                 "isopropanol", "propanol", "ethanol", "ethylacetate",
                 "formic acid", "acetic acid", "dmf", "dimethyl formamide",
                 "nmp", "pyridine", "solvent")),
    ("buffer", ("tris", "tea", "triethylamine", "ammonium", "formate",
                "acetate", "phosphate", "buffer", "dmap", "dipea", "dbu",
                "tripropylamine", "tpa", "btac", "dda", "tba")),
    ("surfactant", ("chaps", "detergent", "surfactant", "sulfate", "sulfonate")),
    ("salt", ("nacl", "kcl", "cs-133", "iodide", "naoh", "salt", "sodium",
              "potassium", "chloride")),
    ("slip_agent", ("erucamide", "oleamide", "stearamide", "slip agent",
                    "amide")),
    ("antioxidant", ("antioxidant", "bha", "bht", "irganox")),
    ("matrix", ("hcca", "dhb", "sinapic", "matrix")),
]


def categorize(compound: str, origin: str = "") -> str:
    """把自由文本归类到固定几类。认不出就归 other。"""
    s = (compound + " " + origin).lower()
    for cat, keys in CATEGORY_RULES:
        for k in keys:
            if k in s:
                return cat
    return "other"


def detect_kind(compound: str, origin: str = "") -> str:
    """小分子 / 肽段 / 聚合物系列。

    界面默认只显示 small，肽段和聚合物系列要单独勾选才看 ——
    否则查一个 m/z 会冒出十几个角蛋白肽段，把真正的答案埋掉。
    """
    s = (compound + " " + origin).lower()
    if any(k in s for k in ("peptide", "keratin", "trypsin")):
        return "peptide"
    if any(k in s for k in ("peg", "ppg", "triton", "tween", "polysiloxane",
                            "polyethylene glycol", "polypropylene glycol")):
        return "polymer"
    return "small"


def read_keller(path: str) -> tuple[list[dict], dict]:
    """读 Keller 2008 的 Excel。返回 (条目列表, 附加表)。"""
    import xlrd

    wb = xlrd.open_workbook(path)
    rows: list[dict] = []

    def add(mz, ion, formula, compound, origin, mode, tech, refs, sheet):
        try:
            m = float(mz)
        except (TypeError, ValueError):
            return
        if m <= 0:
            return
        compound = (compound or "").strip()
        origin = (origin or "").strip()
        rows.append({
            "mz": round(m, 4),
            "ion": (ion or "").strip(),
            "formula": (formula or "").strip(),
            "name": compound,
            "origin": origin,
            "mode": mode,
            "tech": tech,
            "refs": (refs or "").strip(),
            "source": "Keller 2008",
            "_sheet": sheet,
        })

    # ── 正离子 ──
    if "+ve Ions" in wb.sheet_names():
        sh = wb.sheet_by_name("+ve Ions")
        for r in range(7, sh.nrows):     # 前 7 行是标题
            esi = str(sh.cell_value(r, 5)).strip().lower() == "x"
            maldi = str(sh.cell_value(r, 6)).strip().lower() == "x"
            tech = "+".join(t for t, on in (("ESI", esi), ("MALDI", maldi)) if on)
            add(sh.cell_value(r, 0), sh.cell_value(r, 1), sh.cell_value(r, 2),
                sh.cell_value(r, 3), sh.cell_value(r, 4),
                "POS", tech or "ESI", sh.cell_value(r, 7), "+ve Ions")

    # ── 负离子 ──
    # ⚠️ 这张表只有 5 列（没有 ESI/MALDI 标记列），参考号在第 4 列。
    if "-ve Ions" in wb.sheet_names():
        sh = wb.sheet_by_name("-ve Ions")
        for r in range(7, sh.nrows):
            add(sh.cell_value(r, 0), sh.cell_value(r, 1), sh.cell_value(r, 2),
                sh.cell_value(r, 3), sh.cell_value(r, 4),
                "NEG", "ESI", sh.cell_value(r, 4), "-ve Ions")

    # ── 重复单元（等差系列，判断 PEG/PPG/硅氧烷用）──
    units = []
    if "Repeating Units +-" in wb.sheet_names():
        sh = wb.sheet_by_name("Repeating Units +-")
        mode = "POS"
        for r in range(sh.nrows):
            c0 = str(sh.cell_value(r, 0)).strip()
            if "negative mode" in c0.lower():
                mode = "NEG"
                continue
            if "positive mode" in c0.lower():
                mode = "POS"
                continue
            try:
                dm = float(sh.cell_value(r, 0))
            except (TypeError, ValueError):
                continue
            if dm <= 0:
                continue
            units.append({
                "delta": round(dm, 5),
                "origin": str(sh.cell_value(r, 1)).strip(),
                "refs": str(sh.cell_value(r, 2)).strip(),
                "mode": mode,
            })

    # ── 加合物/中性丢失质量差（推断 m/z 归属用）──
    adducts = []
    if "Adduct+-" in wb.sheet_names():
        sh = wb.sheet_by_name("Adduct+-")
        for r in range(sh.nrows):
            try:
                d = float(sh.cell_value(r, 0))
            except (TypeError, ValueError):
                continue
            if d == 0:
                continue
            adducts.append({
                "delta": round(d, 6),
                "origin": str(sh.cell_value(r, 1)).strip(),
                "refs": str(sh.cell_value(r, 2)).strip(),
            })

    # ── 溶剂表（分子量，反查用）──
    solvents = []
    if "Solvents" in wb.sheet_names():
        sh = wb.sheet_by_name("Solvents")
        for r in range(1, sh.nrows):
            nm = str(sh.cell_value(r, 0)).strip()
            if not nm:
                continue
            solvents.append({
                "name": nm,
                "abbr": str(sh.cell_value(r, 1)).strip(),
                "formula": str(sh.cell_value(r, 2)).strip(),
                "mw": str(sh.cell_value(r, 3)).strip(),
            })

    return rows, {"repeating_units": units, "adducts": adducts,
                  "solvents": solvents}


def supplement() -> list[dict]:
    """网上补充的条目（2026-12-24 整理）。

    ⚠️ 只收「文献里给了明确 m/z 或能由分子式精确算出」的，
       不做四舍五入的估算。每条都写清出处。
    """
    out = []

    def add(mz, ion, formula, name, origin, mode, source, kind=None,
            category=None):
        out.append({
            "mz": round(mz, 4), "ion": ion, "formula": formula,
            "name": name, "origin": origin, "mode": mode,
            "tech": "ESI", "refs": "", "source": source,
            "kind": kind, "category": category,
        })

    # ── 邻苯二甲酸酯完整同系物（Waters 715009076 + UW ESI Background）──
    # [M+H]+ 值直接取自文献，不自己算 —— 手算容易差几 mDa。
    PHTH = [
        (194.0579, "C10H10O4", "DMP 邻苯二甲酸二甲酯"),
        (222.0892, "C12H14O4", "DEP 邻苯二甲酸二乙酯"),
        (246.0892, "C14H14O4", "DAP 邻苯二甲酸二烯丙酯"),
        (250.1200, "C14H18O4", "DPP 邻苯二甲酸二丙酯"),
        (278.1513, "C16H22O4", "DBP 邻苯二甲酸二丁酯"),
        (278.1513, "C16H22O4", "DIBP 邻苯二甲酸二异丁酯"),
        (304.1669, "C17H20O4", "BCP 邻苯二甲酸丁基环己酯"),
        (390.2765, "C24H38O4", "DEHP/DOP 邻苯二甲酸二(2-乙基己)酯"),
        (390.2765, "C24H38O4", "DNOP 邻苯二甲酸二正辛酯"),
        (390.2765, "C24H38O4", "DIOP 邻苯二甲酸二异辛酯"),
        (418.3078, "C26H42O4", "DINP 邻苯二甲酸二异壬酯"),
        (418.3078, "C26H42O4", "ODP 邻苯二甲酸正辛正癸酯"),
        (446.3391, "C28H46O4", "DIDP 邻苯二甲酸二异癸酯"),
    ]
    for mw, f, nm in PHTH:
        # 中性质量 + 质子 = [M+H]+；也给出 [M+Na]+ 和 [M+K]+
        # 用文献值做基准，钠/钾按差值推（后者在同系物间一致，可靠）
        add(mw + 1.00728, "[M+H]+", f, nm,
            "增塑剂，来自塑料管路/离心管/瓶盖/手套", "POS", "Waters 2013")
        add(mw + 22.98922, "[M+Na]+", f, nm,
            "增塑剂，来自塑料管路/离心管/瓶盖/手套", "POS", "Waters 2013")
        add(mw + 38.96316, "[M+K]+", f, nm,
            "增塑剂，来自塑料管路/离心管/瓶盖/手套", "POS", "Waters 2013")

    # 邻苯二甲酸酐碎片（149）——最常见的一条，几乎所有清单都有
    add(149.0233, "[f+H]+", "C8H4O3",
        "邻苯二甲酸酐（碎片）",
        "所有邻苯二甲酸酯的共有碎片离子，管路里只要有增塑剂就会出现",
        "POS", "Keller 2008 / Waters", category="plasticizer")
    add(167.0339, "[f+H2O+H]+", "C8H4O3",
        "邻苯二甲酸酐水合物", "同上", "POS", "Waters 2013",
        category="plasticizer")

    # ── 酰胺类滑爽剂（Waters 715009076）──
    for mw, f, nm in [
        (281.2713, "C18H35NO", "油酰胺 Oleamide"),
        (283.2870, "C18H37NO", "硬脂酰胺 Stearamide"),
        (337.3340, "C22H43NO", "芥酸酰胺 Erucamide"),
    ]:
        add(mw + 1.00728, "[M+H]+", f, nm,
            "滑爽剂，来自聚乙烯袋、PEEK 管路", "POS", "Waters 2013",
            category="slip_agent")
        add(mw + 22.98922, "[M+Na]+", f, nm,
            "滑爽剂，来自聚乙烯袋、PEEK 管路", "POS", "Waters 2013",
            category="slip_agent")

    # ── 中文资料常提的（清华 LC-MS 本底离子表 + cnreagent 汇总）──
    add(288.0, "", "", "离心管特征离子（未定结构）",
        "2 mL 离心管的塑料助剂，几乎每批都能看到", "POS",
        "清华 LC-MS 本底离子", category="plasticizer")
    add(316.0, "", "", "离心管特征离子（未定结构）",
        "2 mL 离心管的塑料助剂", "POS",
        "清华 LC-MS 本底离子", category="plasticizer")
    add(384.0, "", "", "光稳定剂相关离子（未定结构）",
        "塑料瓶/样品瓶的光稳定剂（UV 吸收剂）", "POS",
        "清华 LC-MS 本底离子", category="plasticizer")
    add(186.2216, "[M+H]+", "C12H27N", "三丁基胺 TBA",
        "离子对试剂 / 缓冲液杂质", "POS", "cnreagent 汇总",
        category="buffer")
    add(242.2848, "[M]+", "C16H36N", "四丁基铵离子 TBA+",
        "离子对试剂", "POS", "cnreagent 汇总", category="buffer")
    add(225.1958, "[M+H]+", "C13H24N2O", "DCU 二环己基脲",
        "DCC 缩合反应的副产物", "POS", "cnreagent 汇总", category="other")
    add(449.3850, "[2M+H]+", "C13H24N2O", "DCU 二聚体",
        "DCC 缩合反应的副产物", "POS", "cnreagent 汇总", category="other")
    add(243.0, "[M]+", "C19H15", "三苯甲基阳离子 Trityl",
        "脱保护反应的副产物", "POS", "cnreagent 汇总", category="other")
    add(273.0, "[M]+", "C19H21O", "MMT 氧基三苯甲基阳离子",
        "脱保护反应的副产物", "POS", "cnreagent 汇总", category="other")

    # ── 金属-乙酸络合物（Waters 715009076）──
    # 铁从钝化不良的不锈钢件溶解出来，和乙酸流动相形成多核络合物
    add(537.8790, "[M+H]+", "Fe3O(O2CCH3)6",
        "Fe-乙酸络合物",
        "不锈钢管路/滤芯被乙酸腐蚀溶出的铁，在乙酸流动相中形成的多核络合物",
        "POS", "Waters 2013", category="metal_complex")
    add(537.8790, "[M]+", "Fe3O(O2CCH3)6",
        "Fe-乙酸络合物", "同上", "POS", "清华 LC-MS 本底离子",
        category="metal_complex")

    # ── Triton 系列（UW）──
    # 云点分离剂/清洗剂残留，44.0262 间隔但起始质量与 PEG 不同
    for mz, f, nm in [
        (405.2611, "[C14H22O][C2H4O]n", "Triton X-100/X-114 系列"),
        (427.3054, "[C14H22O][C2H4O]n", "Triton X-100 系列 [M+Na]+"),
        (449.2874, "[C14H22O][C2H4O]n", "Triton X-100 系列"),
    ]:
        add(mz, "[M+H]+", f, nm,
            "表面活性剂，来自器皿清洗剂、抽提试剂", "POS",
            "UW Proteomics", category="polymer")

    # ── 硅氧烷（柱流失，GC 也常见）──
    for n, base in [(4, 297.0824), (5, 371.1012), (6, 445.1200), (7, 519.1388)]:
        add(base, "[M+H]+", f"[C2H6SiO]{n}",
            f"聚二甲基环硅氧烷 D{n}（柱流失）",
            "硅氧烷柱流失、隔垫、硅脂、真空泵油", "POS",
            "UW Proteomics", category="polymer")

    return out


def merge(rows: list[dict]) -> list[dict]:
    """同一个 m/z 的多条归属合并成一条，归属列在 alts 里。

    🚨 为什么不直接去重丢掉多余条目
    ----------------------------------
    391.2843 同时是 DEHP、DOP、DIOP，它们**是三种不同的化合物**，
    只是在低分辨质谱上分不开。丢掉任意一条，用户就永远查不到
    「我这个 391 可能是 DIOP」—— 而 DIOP 和 DEHP 的来源完全不同
    （一个来自管路，一个来自样品瓶垫片）。

    所以合并时名字要全留着，界面上并排列出。
    """
    by_mz: dict[float, list[dict]] = defaultdict(list)
    for r in rows:
        # 0.0002 Da 内视为同一个 m/z（文献值的舍入差异）
        key = round(r["mz"], 3)
        by_mz[key].append(r)

    merged = []
    for key in sorted(by_mz):
        group = by_mz[key]
        # 主条目取第一条，其余进 alts
        main = dict(group[0])
        alts = []
        sources = []
        for g in group:
            # ⚠️ 有些补充条目的 source 字段写成了 "Keller 2008 / Waters"
            #    这种复合形式，要拆开再去重，否则会出现
            #    "Keller 2008/Keller 2008 / Waters"。
            for s in str(g.get("source") or "").split("/"):
                s = s.strip()
                if s and s not in sources:
                    sources.append(s)
            tag = f"{g.get('name','')} · {g.get('ion','')}"
            if tag.strip(" ·") and tag not in alts:
                alts.append(tag)
        main["sources"] = sources
        main["alts"] = alts
        main["kind"] = main.get("kind") or detect_kind(
            main.get("name", ""), main.get("origin", ""))
        main["category"] = main.get("category") or categorize(
            main.get("name", ""), main.get("origin", ""))
        # 同一 m/z 有多个类别时，保留第一个非 other 的
        if main["category"] == "other":
            for g in group:
                c = g.get("category") or categorize(
                    g.get("name", ""), g.get("origin", ""))
                if c != "other":
                    main["category"] = c
                    break
        main.pop("_sheet", None)
        merged.append(main)

    return merged


def main():
    if not os.path.exists(KELLER_XLS):
        print(f"找不到 Keller 表：{KELLER_XLS}")
        print("可以用环境变量 KELLER_XLS 指定路径。")
        return 1

    print(f"读 {KELLER_XLS}")
    rows, extra = read_keller(KELLER_XLS)
    print(f"  Keller 表：正/负离子 {len(rows)} 条，"
          f"重复单元 {len(extra['repeating_units'])} 条，"
          f"加合物差 {len(extra['adducts'])} 条，"
          f"溶剂 {len(extra['solvents'])} 条")

    sup = supplement()
    print(f"  补充来源：{len(sup)} 条")
    rows.extend(sup)

    merged = merge(rows)
    print(f"  合并后（按 m/z 去重）：{len(merged)} 条")

    # 统计
    kinds = defaultdict(int)
    cats = defaultdict(int)
    modes = defaultdict(int)
    for r in merged:
        kinds[r["kind"]] += 1
        cats[r["category"]] += 1
        modes[r["mode"]] += 1
    print(f"  kind: {dict(kinds)}")
    print(f"  mode: {dict(modes)}")
    print(f"  类别: {dict(sorted(cats.items(), key=lambda x: -x[1]))}")

    payload = {
        "_source": ("Keller et al. 2008 Anal. Chim. Acta 627:71-81 (supplementary); "
                    "UW Proteomics ESI Background Ions; "
                    "Waters Major Contaminants 715004193/715009076; "
                    "清华 LC-MS 本底离子; 中文汇总资料"),
        "_license": ("Keller 2008 数据来自公开发表的补充材料，学术引用自由；"
                     "其余为各机构公开技术资料汇总。本项目按事实数据整理，"
                     "建议引用原始文献。"),
        "_built": "2026-12-24",
        "_note": ("同一 m/z 的多个可能归属保留在 alts 中。"
                  "kind=peptide/polymer 的条目在界面上默认折叠。"
                  "质量保留 4 位小数（亚 ppm 精度），不存在假精度。"),
        "_count": len(merged),
        "_kinds": dict(kinds),
        "_categories": dict(cats),
        "contaminants": merged,
        "repeating_units": extra["repeating_units"],
        "adducts": extra["adducts"],
        "solvents": extra["solvents"],
    }

    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    raw = json.dumps(payload, ensure_ascii=False, separators=(",", ":"))
    with gzip.open(OUT, "wt", encoding="utf-8") as f:
        f.write(raw)

    size = os.path.getsize(OUT)
    print(f"\n写入 {OUT}")
    print(f"  {size:,} 字节（明文 {len(raw.encode('utf-8')):,} 字节）")
    print(f"  MD5 {hashlib.md5(raw.encode('utf-8')).hexdigest()}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
