# -*- coding: utf-8 -*-
"""化合物名称查询：分子式 → 最可能的几个化合物 + 类别。

数据来源（两个库合并，都可用商用）
------------------------------
data/compounds.json.gz，由 build_compounds_chebi.py 生成：

  ChEBI（EMBL-EBI，CC BY 4.0）
    - chemical_data.tsv  分子式 + 精确质量
    - compounds.tsv      名称 + EBI 校对星级
    - chebi_lite.obo     is_a 本体 → 化合物类别
    - database_accession 跨库映射 → KEGG 编号（排序依据）

  LIPID MAPS LMSD（CC BY 4.0，由 build_lipids.py 补入）
    - LMSD.sdf           脂质结构 + ABBREVIATION（`PC 34:1` 这种写法）
    - 只补脂类：ChEBI 里的脂质全是 IUPAC 长名，对脂质组学没用

详见两个构建脚本的文件头。

设计原则（2026-12-23 泰哥要求）
----------------------------
1. **只给 top5，不假装确定**：同一个分子式可能有上百个同分异构体，
   我们只能给出「最常见的那几个」。界面必须显示成「可能是」，
   不能写成「就是」。
2. **一定附上类别**：让人一眼知道这是氨基酸还是糖，
   比自己读英文名快。
3. **查不到就老实说查不到**：返回空列表，不要用猜测填空。
4. **数据来源要透明**：许可、库规模、排序依据都通过 meta() 暴露，
   界面上要能查到。
"""
import gzip
import json
import os
import re
import sys

_DB = None
_META = None
_ZH = None


def _data_dir() -> str:
    """data/ 目录在哪。分三种情况（2026-12-24 打包时踩到）。

    ① PyInstaller 单文件 exe  —— __file__ 指向临时解压目录
       （_MEIPASS），数据连同 exe 一起被临时解出来，能读到，
       但只读、退出即删。适合「数据不在外面露着」的分发方式。
    ② exe 同级放了 data/      —— 优先用这个，用户可以自己换数据文件
       （比如换成自己实验室的化合物库），不用重打包。
    ③ 源码直接跑              —— __file__ 就是项目目录，用项目里的 data/。

    ⚠️ 顺序很重要：② 必须排在 ① 前面，否则用户替换的同级 data/
       永远不生效 —— 程序会一直读临时目录里的那份。
    """
    env = os.environ.get("MOLPREDICT_DATA")
    if env and os.path.isdir(env):
        return env

    if getattr(sys, "frozen", False):
        exe_dir = os.path.dirname(os.path.abspath(sys.executable))
        beside = os.path.join(exe_dir, "data")
        if os.path.isdir(beside):
            return beside
        # 单文件模式下数据被解到 _MEIPASS
        return os.path.join(getattr(sys, "_MEIPASS", exe_dir), "data")

    return os.path.join(os.path.dirname(os.path.abspath(__file__)), "data")


_DATA = _data_dir()
_PATH_GZ = os.path.join(_DATA, "compounds.json.gz")
_PATH_JSON = os.path.join(_DATA, "compounds.json")
# 中文名表三个来源，**分开存、分优先级**读取（数字是实际条数，别凭印象写）：
#   zh_manual.json   —— 人工逐条核对的核心代谢物（970 条），优先级最高
#   zh_labels.json   —— 从 Wikidata 抓的社区标签（3255 条），中间档
#   zh_fallback.json —— 按父类回退的兜底（177 条），最低
#
# 🚨 为什么不合成一个文件（2026-12-23）
#   ① 抓取脚本是边抓边写盘的，我在旁边往里写会互相覆盖
#   ② 来源的**可信度不同**：人工核对过的可以直接信，
#      Wikidata 社区标签繁简混杂、偶尔张冠李戴，界面上要区别标注
#   ③ 出问题能单独换掉其中一个，另一批不动
#
# ⚠️ 键是 **ChEBI ID**（字符串），不是分子式。查法：先按分子式拿到
#    化合物条目，用条目的 id 来这里取中文名（见 zh_name）。
_PATH_ZH_MANUAL = os.path.join(_DATA, "zh_manual.json")
_PATH_ZH = os.path.join(_DATA, "zh_labels.json")
_PATH_ZH_FALLBACK = os.path.join(_DATA, "zh_fallback.json")

_ZH_SRC = None      # 'manual' / 'wikidata' / 'fallback'，供界面标注出处


def _read_json(p):
    try:
        with open(p, encoding="utf-8") as fp:
            return json.load(fp)
    except Exception:
        return {}


def _load_zh():
    """加载中文名表，按优先级合并成一个 dict。

    合并顺序决定优先级：后写的覆盖先写的，所以手工表放最后。

    🚨 为什么不并进 compounds.json.gz（2026-12-23）
    --------------------------------------------
    中文名来自 Wikidata（CC0），和 ChEBI（CC BY 4.0）是**两个不同的库、
    两个不同的许可**。并进同一个文件会让许可信息说不清 ——
    万一将来要单独换掉某一批中文名，也没法只动那一部分。
    分开存，meta() 里能分别标注出处。

    规模：手工 500 + Wikidata 4000 + 回退 180 ≈ 4700 条，
    明文 130 KB，没必要再压。
    """
    global _ZH, _ZH_SRC
    if _ZH is not None:
        return _ZH
    fallback = _read_json(_PATH_ZH_FALLBACK)
    wiki = _read_json(_PATH_ZH)
    manual = _read_json(_PATH_ZH_MANUAL)
    # 逐层覆盖：回退 < Wikidata < 手工
    _ZH = {}
    _ZH.update(fallback)
    _ZH.update(wiki)
    _ZH.update(manual)
    _ZH_SRC = {"manual": manual, "wikidata": wiki, "fallback": fallback}
    return _ZH


def zh_name(row: dict) -> str:
    """这条记录的中文名，没有就返回空串。

    ⚠️ 只认 ChEBI ID 查表，**不做任何机器翻译**。
       宁可显示英文名，也不能编一个可能是错的中文名 ——
       `3'-phospho-5'-adenylyl sulfate` 直译成
       「3'-磷酸-5'-腺苷酰硫酸」看着像对，但没人这么叫。

    ⚠️ 脂质条目（src=LM）没有 ChEBI ID，查不到中文名是正常的。
       `PC 34:1` 这种本来就是国际通用的缩写，不需要中文。
    """
    cid = row.get("id")
    if not cid:
        return ""
    return _load_zh().get(str(cid), "")


def zh_origin(row: dict) -> str:
    """中文名是哪来的：'manual' / 'wikidata' / 'fallback' / ''。

    界面上要能区分 —— 人工核对过的和 Wikidata 社区标签，
    可信度不是一回事，用户有权知道。
    """
    cid = row.get("id")
    if not cid or not _load_zh():
        return ""
    cid = str(cid)
    src = _ZH_SRC or {}
    for tag in ("manual", "wikidata", "fallback"):
        if cid in (src.get(tag) or {}):
            return tag
    return ""


def zh_meta() -> dict:
    """中文名表的来源信息（界面上标注出处用）。"""
    d = _load_zh()
    src = _ZH_SRC or {}
    return {
        "source": "人工核对 + Wikidata",
        "license": "人工表：本项目自建；Wikidata：CC0 1.0（公有领域）",
        "n_labels": len(d),
        "n_manual": len(src.get("manual") or {}),
        "n_wikidata": len(src.get("wikidata") or {}),
        "n_fallback": len(src.get("fallback") or {}),
        "property": "P683 (ChEBI ID) → rdfs:label @zh，经 OpenCC t2s 转简体",
        "caveat": ("核心代谢物（氨基酸、TCA、糖酵解、核苷酸、常见脂肪酸、"
                   "胆汁酸、激素等）为人工核对；其余为 Wikidata 社区标签，"
                   "覆盖不全（约 3 成）。没有中文名的保持英文名，"
                   "不做机器翻译。"),
    }


def _open_db():
    """优先读 .gz（1.8 MB），兼容旧的无压缩 .json（9 MB）。

    2026-12-23 改：库从 38 个分子式扩到 50009 个，明文 9 MB 太大，
    改为 gzip 存储（5.3 倍压缩，解压只多 19 ms）。
    保留 .json 分支是为了让老的 data 目录仍能用，不至于一升级就崩。
    """
    if os.path.exists(_PATH_GZ):
        with gzip.open(_PATH_GZ, "rt", encoding="utf-8") as fp:
            return json.load(fp)
    if os.path.exists(_PATH_JSON):
        with open(_PATH_JSON, encoding="utf-8") as fp:
            return json.load(fp)
    raise FileNotFoundError("compounds.json(.gz) 不存在，"
                            "请先运行 build_compounds_chebi.py")


def _load():
    global _DB, _META
    if _DB is not None:
        return _DB
    try:
        raw = _open_db()
        _DB = raw.get("compounds") or {}
        _META = {k: raw.get(k, "") for k in
                 ("_source", "_license", "_built", "_note",
                  "_source_lipid", "_license_lipid")}
    except Exception:
        _DB = {}
        _META = {}
    return _DB


def meta() -> dict:
    """库的来源信息，界面上要标出来（透明比好看重要）。

    ⚠️ 这里刻意把 license 一起返回：软件要公开，用户有权知道
    数据能不能商用。ChEBI 和 LIPID MAPS 都是 CC BY 4.0
    （可商用需署名），和之前用 KEGG（商用需授权）不是一回事。
    """
    _load()
    m = dict(_META or {})
    m["n_formula"] = len(_DB or {})
    m["n_entry"] = sum(len(v) for v in (_DB or {}).values())
    # 中文名表单独标注：它是 Wikidata（CC0），不和 ChEBI 混在一起
    m["zh"] = zh_meta()
    return m


def lookup(formula: str, limit: int = 5) -> list[dict]:
    """分子式 → [{'name','class','kegg','stars','id','alias','src'}, ...]

    已按「最可能」排序（ChEBI 侧看 KEGG 收录/编号/星级，
    脂质侧看 headgroup 常见度，见构建脚本）。

    字段说明：
      alias —— 同一物质的另一种写法。脂质常有双名，例如
               `phosphatidylcholine 34:1` 的 alias 是 `PC 34:1`。
               脂质组学用户只认后者。
      src   —— "LM" 表示这条来自 LIPID MAPS（纯脂质条目），
               空表示来自 ChEBI。界面可据此显示「脂质」标记。

    返回空列表表示库里没有这个分子式 —— 这不是错误，
    只是说明「我们没收录」，界面要说清楚。
    """
    if not formula:
        return []
    rows = _load().get(formula) or []

    # ── 按「最终显示名」去重（2026-12-23 晚补）─────────────────────
    # 🚨 为什么在这里做，而不是在构建时做
    # 构建时的去重键是 alias（`_dedup_key`），只能合并「两边都有 alias 且
    # 归一化后相同」的情况。实测发现漏掉一大类：
    #     C42H82NO8P: `phosphatidylethanolamine (18:0/19:1)` 和 `PE 37:1`
    #                 —— 前者 alias 为空，去重键返回 ""，直接跳过查重
    #     C39H76NO8P: `PC 31:1`(ChEBI) 和 `PC 31:1`(LM) —— 后者 alias 为空
    # 结果是同一个物质在 top5 里占两个槽，白白浪费候选位。
    #
    # 放在查询层做的好处：判据就是用户眼睛看到的那个字符串，不会出现
    # 「构建时认为不同、显示时看着一样」的落差。388 个分子式 / 397 条重复
    # 都是这么抓出来的。
    #
    # 保留哪条：名字更短的（`PC 31:1` 优于 `phosphatidylcholine 31:1`）；
    # 等长时优先有 KEGG 编号的（KEGG 收录 = 更强的存在证据）。
    dedup: dict[str, int] = {}
    keep: list[dict] = []
    for r in rows:
        item = {
            "name": r.get("name") or "",
            "class": r.get("class") or "",
            "kegg": r.get("kegg") or "",
            "stars": r.get("stars"),
            "id": r.get("id") or "",
            "alias": r.get("alias") or "",
            "src": r.get("src") or "",
        }
        key = display_name(item)
        if key in dedup:
            old = keep[dedup[key]]
            better = (len(key) < len(display_name(old))) or (
                len(key) == len(display_name(old))
                and not old["kegg"] and item["kegg"])
            if better:
                # 把旧条目独有的信息搬过去，别丢。
                # ⚠️ 但 **src 不搬**：它表示「这一行是哪个库给的」，
                #    属于出处，不是化合物属性。实测搬了之后
                #    `sphingomyelin 34:1`（ChEBI 收录的）被标成 LIPID MAPS，
                #    等于对外说"这个名字来自 LMSD"，是错的。
                for f in ("id", "kegg", "stars"):
                    if not item[f] and old[f]:
                        item[f] = old[f]
                keep[dedup[key]] = item
            else:
                for f in ("id", "kegg", "stars"):
                    if not old[f] and item[f]:
                        old[f] = item[f]
            continue
        dedup[key] = len(keep)
        keep.append(item)
    return keep[:limit]


# 本身就是缩写的名字：`PC 34:1` / `TG 52:3` / `ST 27:1;O;S` / `MG O-20:4`
_AB_NAME_RE = re.compile(r"^[A-Za-z][A-Za-z0-9\-]{0,9}\s+\S*\d+:\d+\S*$")

# 超过这个长度就认为不适合直接显示（通常是 IUPAC 系统名）
_LONG_NAME = 40


def display_name(row: dict) -> str:
    """界面上该显示的名字。

    ── 为什么不是「有别名就用别名」（2026-12-23 晚修正） ────────────────
    第一版规则是「alias 比 name 短就用 alias」。这条规则把
    `cholesterol`（11 字符）显示成了 `ST 27:1;O`（10 字符，更短）——
    **名字反而更难懂了**。

    缩写的价值在于「让几十个字符的 IUPAC 名变得可读」，不是
    「把已有的俗名替换掉」。`cholesterol` 谁都认识，`ST 27:1;O`
    还要在脑子里翻译一遍。

    所以现在的规则是有序的五条：
      ① 名字本身就是缩写（`PC 34:1`）→ 用它，alias 是别的写法也不用换
      ② 名字是编码式（`triacylglycerol 52:3`）→ 换成 alias（`TG 52:3`）
      ③ 名字太长（>40 字符，典型是 IUPAC 名）→ 换成 alias
      ④ 名字是「具体俗名 + 别名是泛化编码」→ **保留原名**
      ⑤ 其余（俗名）→ **保留原名**，哪怕 alias 更短

    ④ 是为了 `Mevalonic acid` 这种（2026-12-23 晚发现）：LIPID MAPS 把
    甲羟戊酸归为「羟基脂肪酸」，别名 `FA 6:0;O2`。技术上没错 ——
    LMSD 的 MAIN_CLASS 确实是 `Fatty Acids and Conjugates`，
    SUB_CLASS 是 `Hydroxy fatty acids`，CHEBI_ID 17710 也对得上。
    但对做代谢组学的人来说，「甲羟戊酸」（胆固醇合成的关键中间体）
    远远比「6 碳二羟基脂肪酸」有信息量。**生化身份 > 结构归类。**
    """
    name = row.get("name") or ""
    alias = row.get("alias") or ""
    if not alias or alias == name:
        return name
    # ① 名字本身已经是标准缩写
    if _AB_NAME_RE.match(name.strip()):
        return name
    # ② 编码式名（构建时按 `类别词 N:M` 或 `类别词(链组成)` 生成的 alias）
    if _looks_coded(name):
        return alias
    # ③ 太长的 IUPAC 名
    if len(name) > _LONG_NAME:
        return alias
    # ④ 具体俗名 + 泛化编码别名 → 俗名更有信息量
    if _is_specific_trivial(name) and _AB_NAME_RE.match(alias.strip()):
        return name
    # ⑤ 俗名：保留
    return name


# 泛化编码的别名：`FA 6:0;O2` / `ST 27:1;O` / `PC 34:1` —— 都带碳数编码
def _is_specific_trivial(name: str) -> bool:
    """名字是不是「具体的化合物俗名」（而不是类别描述）。

        Mevalonic acid       → True   具体化合物
        α-tocopherol         → True
        cholesterol          → True
        Fatty acid 6:0       → False  类别描述
        Phosphatidylcholine  → False  类别描述（一整类脂质共用的名字）
        Wax ester            → False

    判据：不含碳数编码，且不是已知的类别词。宁可判 False（那就用缩写），
    因为「把 IUPAC 名换成缩写」是安全方向，「把缩写换成类别名」不是。
    """
    s = (name or "").strip()
    if not s:
        return False
    # 含碳数编码就不是具体俗名
    if re.search(r"\d+:\d+", s):
        return False
    # 已知的类别词（出现在 _LIPID_CLASS_WORDS 里）就不是具体俗名
    low = s.lower()
    for w in _LIPID_CLASS_WORDS:
        if low == w or low.startswith(w + " ") or low == w + "s":
            return False
    return True


# 脂质的大类词。出现在名字里说明这是「一整类」的名字，不是某个具体化合物。
_LIPID_CLASS_WORDS = (
    "fatty acid", "fatty alcohol", "fatty aldehyde", "wax ester",
    "triacylglycerol", "diacylglycerol", "monoacylglycerol",
    "phosphatidylcholine", "phosphatidylethanolamine",
    "phosphatidylserine", "phosphatidylglycerol", "phosphatidylinositol",
    "phosphatidic acid", "sphingomyelin", "ceramide",
    "cholesterol ester", "sterol", "steroid", "bile acid",
    "monogalactosyldiacylglycerol", "digalactosyldiacylglycerol",
    "sulfoquinovosyldiacylglycerol", "cardiolipin",
    "lysophosphatidylcholine", "lysophosphatidylethanolamine",
    "diacylglyceryl", "lipid", "glycerolipid", "glycerophospholipid",
    "sphingolipid", "phosphosphingolipid", "glycosphingolipid",
)


_CODE_TAIL_RE = re.compile(r"\s*\(?[0-9]{1,2}:[0-9]{1,2}(?:[/;][^()]*)?\)?\s*$")


def _looks_coded(name: str) -> bool:
    """名字是不是「类别词 + 碳数编码」的形式（而不是真正的化学名）。

        triacylglycerol 52:3                    → True
        phosphatidylethanolamine (16:0/18:1)    → True
        cholesterol                             → False
        1-palmitoyl-2-oleoyl-sn-glycero-3-...   → False
    """
    s = (name or "").strip()
    m = _CODE_TAIL_RE.search(s)
    if not m:
        return False
    head = s[:m.start()].strip()
    # 编码式名的前半部分是纯字母词（允许连字符/空格），不含位标数字
    return bool(head) and bool(re.fullmatch(r"[A-Za-z][A-Za-z\s\-]*", head))


def has(formula: str) -> bool:
    return bool((_load().get(formula) or []))


def classes_of(formula: str) -> list[str]:
    """这个分子式下所有候选的类别（去重），用于界面显示一行摘要。"""
    seen, out = set(), []
    for r in _load().get(formula) or []:
        c = r.get("class") or ""
        if c and c not in seen:
            seen.add(c)
            out.append(c)
    return out


if __name__ == "__main__":
    import sys
    try:
        sys.stdout.reconfigure(encoding="utf-8")
    except Exception:
        pass
    m = meta()
    print(f"库：{m['n_formula']} 个分子式 / {m['n_entry']} 条，"
          f"构建于 {m['_built']}")
    print(f"来源：{m['_source']}")
    print(f"许可：{m['_license']}")
    if m.get("_source_lipid"):
        print(f"脂质：{m['_source_lipid']}")
        print(f"      {m['_license_lipid']}")
    print()

    # 前 5 个是常规代谢物，后 5 个是脂质（检验 alias/LIPID MAPS 是否生效）
    cases = ["C6H13NO2", "C6H12O6", "C6H8O7", "C5H14NO", "C10H16N5O13P3",
             "C42H82NO8P", "C55H100O6", "C39H79N2O6P", "C34H67NO3",
             "C27H46O", "C99H99"]
    for f in cases:
        rows = lookup(f)
        if not rows:
            print(f"{f:16s} 库里没有这个分子式")
            continue
        print(f"{f:16s}  " + "、".join(classes_of(f)))
        for r in rows:
            tag = " [脂质]" if r["src"] == "LM" else ""
            show = display_name(r)
            alt = f"  （原名 {r['name'][:32]}…）" if show != r["name"] else ""
            print(f"   {show[:44]:46s} {r['class'] or '—':10s}"
                  f" {r['kegg']}{tag}{alt}")
