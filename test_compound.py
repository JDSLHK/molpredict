# -*- coding: utf-8 -*-
"""化合物库回归测试：验证「top5 + 类别」的质量。

这个测试很关键，因为库是从外部数据（ChEBI）生成的，
换数据、改排序规则、改类别映射都可能悄悄把核心代谢物排错。
每次改 build_compounds_chebi.py 后都应该跑一遍。

运行：
  python test_compound.py
"""
import sys
import json
import os

try:
    sys.stdout.reconfigure(encoding="utf-8")
except Exception:
    pass

import compound_name

_ok = _fail = 0


def check(name, cond, extra=""):
    global _ok, _fail
    if cond:
        _ok += 1
        print(f"  [OK] {name}" + (f"  {extra}" if extra else ""))
    else:
        _fail += 1
        print(f"  [FAIL] {name}" + (f"  {extra}" if extra else ""))


print("=" * 70)
print("化合物库测试")
print("=" * 70)

# ── 1. 库元信息 ───────────────────────────────────────────────────
print("\n1. 库元信息")
m = compound_name.meta()
print(f"   来源：{m.get('_source')}")
print(f"   许可：{m.get('_license')}")
print(f"   规模：{m.get('n_formula')} 个分子式 / {m.get('n_entry')} 条")
check("库已加载", m.get("n_formula", 0) > 0, f"{m.get('n_formula')} 个分子式")
check("规模过万（不是旧的 38 个）", m.get("n_formula", 0) > 10000)
check("标注了许可", "CC BY" in (m.get("_license") or ""),
      "软件要公开，必须能证明可商用")

# ── 2. 核心代谢物：top1 必须对 ────────────────────────────────────
print("\n2. 核心代谢物的 top1")
# (分子式, top1 名字必须含的关键词)
TOP1 = [
    ("C2H5NO2", "glycine"), ("C3H7NO2", "alanine"),
    ("C6H13NO2", "leucine"), ("C5H9NO2", "proline"),
    ("C9H11NO2", "phenylalanine"), ("C11H12N2O2", "tryptophan"),
    ("C6H14N4O2", "arginine"), ("C6H9N3O2", "histidine"),
    ("C5H11NO2S", "methionine"), ("C4H8N2O3", "asparagine"),
    ("C6H12O6", "glucopyranose"), ("C5H10O5", "ribofuranose"),
    ("C12H22O11", "sucrose"), ("C6H8O7", "citric"),
    ("C4H6O4", "succinic"), ("C3H4O3", "pyruvic"),
    ("C2H4O2", "acetic"), ("C16H32O2", "hexadecanoic"),
    ("C18H32O2", "linoleic"), ("C5H14NO", "choline"),
    ("C7H15NO3", "carnitine"), ("C4H9N3O2", "creatine"),
    ("C10H16N5O13P3", "ATP"), ("C5H5N5", "adenine"),
    ("C5H4N4O", "hypoxanthine"), ("C27H46O", "cholesterol"),
    ("C8H10N4O2", "caffeine"),
]
for f, kw in TOP1:
    rows = compound_name.lookup(f, limit=5)
    got = rows[0]["name"] if rows else "(空)"
    check(f"{f} top1 含 {kw}", kw.lower() in got.lower(), got[:40])

# ── 3. 类别必须对 ─────────────────────────────────────────────────
print("\n3. 化合物类别")
CLS = [
    ("C2H5NO2", ("氨基酸",)), ("C6H13NO2", ("氨基酸",)),
    ("C4H9N3O2", ("氨基酸",)),
    ("C6H12O6", ("糖", "醇")), ("C12H22O11", ("糖", "寡糖")),
    ("C16H32O2", ("脂肪酸",)), ("C18H32O2", ("脂肪酸",)),
    ("C6H8O7", ("有机酸",)), ("C2H4O2", ("有机酸", "脂肪酸")),
    ("C5H14NO", ("季铵盐",)), ("C7H15NO3", ("季铵盐",)),
    ("C10H16N5O13P3", ("核苷酸",)),
    ("C5H5N5", ("核苷碱基", "含氮杂环")),
    # 2026-12-23：接入 LMSD 后胆固醇/stearic 这类被判成更具体的子类
    # （`脂质` → `固醇`，`有机酸` → `脂肪酸`），这是改进不是回归
    ("C27H46O", ("脂质", "固醇")), ("C8H10N4O2", ("生物碱", "含氮杂环")),
    ("C7H6O3", ("酚/苯丙素", "有机酸")),
    # 结构类别兜底（生化类别归不了时）
    ("C8H10O", ("醇", "酚")), ("C13H10", ("芳香烃", "多环芳烃")),
    ("C2H8NO4P", ("有机磷酸", "胺")),
    ("C5H4N4O3", ("含氮杂环", "核苷碱基")),
]
for f, want in CLS:
    rows = compound_name.lookup(f, limit=1)
    cls = rows[0].get("class") if rows else ""
    check(f"{f} 类别含 {'/'.join(want)}", any(w in (cls or "") for w in want),
          cls or "(无)")

# ── 4. top5 数量与去重 ────────────────────────────────────────────
print("\n4. top5 数量与同一物质去重")
for f in ("C6H13NO2", "C6H12O6", "C3H7NO2", "C5H10O5"):
    rows = compound_name.lookup(f, limit=5)
    check(f"{f} 给出 5 个候选", len(rows) == 5, f"{len(rows)} 个")
    # 同一 KEGG 编号不应重复出现（D-fructose / D-fructofuranose 是同一物质）
    keggs = [r["kegg"] for r in rows if r["kegg"]]
    check(f"{f} 无重复 KEGG 编号", len(keggs) == len(set(keggs)),
          f"{keggs}")

# ── 5. 名称干净度 ─────────────────────────────────────────────────
print("\n5. 名称里不能有 ChEBI 标记 / 碎片词")
import re
_TAG = re.compile(r"</?(?:small|i|em|sub|sup|b|strong|span)[^>]*>")
_BAD = re.compile(r"(?i)\b(residue|group|moiety|fragment|mixture|unknown|"
                  r"analogue?|derivative|protein|enzyme|fibrin)\b")
sample_f = ["C6H13NO2", "C6H12O6", "C5H11N3O2", "C5H9NOS", "C2H5NO2"]
for f in sample_f:
    rows = compound_name.lookup(f, limit=5)
    bad = [r["name"] for r in rows if _TAG.search(r["name"]) or _BAD.search(r["name"])]
    check(f"{f} 名称干净", not bad, f"脏：{bad}" if bad else "")

# ── 6. 查不到时老实返回空 ─────────────────────────────────────────
print("\n6. 查不到就是查不到")
check("不存在的分子式返回空", compound_name.lookup("C99H99") == [])
check("空字符串返回空", compound_name.lookup("") == [])
check("has() 对未知式子返回 False", not compound_name.has("C99H99"))
check("has() 对已知式子返回 True", compound_name.has("C6H13NO2"))

# ── 7. 稀有分子式也不能崩 ─────────────────────────────────────────
print("\n7. 边缘情况不崩")
for f in ("C5H12O3S3", "C5H4N4O4S", "H2O", "CO2", "CH4", "C60"):
    try:
        r = compound_name.lookup(f)
        check(f"{f} 查询不崩", True, f"{len(r)} 条")
    except Exception as e:
        check(f"{f} 查询不崩", False, str(e))

# ── 8. 脂质（LIPID MAPS）─────────────────────────────────────────
# 2026-12-23 新增。脂质是代谢组学的主要目标之一，而 ChEBI 里的脂质
# 全是 IUPAC 长名（60+ 字符），脂质组学只认 `PC 34:1` 这种缩写。
# 这组测试保证：① 缩写能查到 ② 类别是脂质子类而不是「季铵盐」
# ③ sn 位置异构体不重复占槽。
print("\n8. 脂质覆盖（LIPID MAPS LMSD）")

# 脂质组学真实靶标：分子式 → 期望能在候选里看到的缩写关键词
LIPID = [
    ("C42H82NO8P", "PC 34:1"),      # 卵磷脂，脂质组学第一目标
    ("C40H80NO8P", "PC 32:0"),
    ("C41H78NO8P", "PE 36:2"),
    ("C55H100O6", "TG 52:3"),       # 甘油三酯
    ("C57H102O6", "TG 54:4"),
    ("C39H72O5", "DG 36:2"),
    ("C39H79N2O6P", "SM 34:1"),     # 鞘磷脂（注意缩写带 ;O2）
    ("C34H67NO3", "Cer 34:1"),      # 神经酰胺
    ("C16H32O2", "FA 16:0"),        # 棕榈酸
    ("C18H36O2", "FA 18:0"),        # 硬脂酸
    ("C18H32O2", "FA 18:2"),        # 亚油酸
    ("C27H46O", "ST 27:1"),         # 胆固醇
]

for f, ab in LIPID:
    rows = compound_name.lookup(f, limit=5)
    # 缩写可能在 name 或在 alias 上，两处都查
    found = any(ab in (r["name"] + " " + r["alias"]) for r in rows)
    shown = " / ".join(compound_name.display_name(r) for r in rows[:3])
    check(f"{f} 能查到 {ab}", found, shown[:70])

# 类别必须是脂质子类（不能是 ChEBI 那种「季铵盐」/「氨基酸」）
print("\n8b. 脂质类别是子类，不是「季铵盐」这种误判")
LIPID_CLS = [
    ("C42H82NO8P", ("磷酸胆碱", "甘油磷脂")),
    ("C41H78NO8P", ("磷酸乙醇胺", "甘油磷脂")),
    ("C55H100O6", ("甘油三酯", "甘油酯", "脂质")),
    ("C39H79N2O6P", ("鞘磷脂", "鞘脂", "脂质")),
    ("C34H67NO3", ("神经酰胺", "鞘脂", "脂质")),
]
for f, want in LIPID_CLS:
    rows = compound_name.lookup(f, limit=5)
    classes = [r.get("class") or "" for r in rows]
    hit = any(any(w in c for w in want) for c in classes)
    check(f"{f} 类别含 {'/'.join(want)}", hit,
          "、".join(c or "空" for c in classes[:3]))

# 脂质缩写不能重复占满整列（同分子式下多个 sn 异构体只算一个）
print("\n8c. 同分子式下脂质缩写不重复")
for f in ("C42H82NO8P", "C55H100O6", "C34H67NO3"):
    rows = compound_name.lookup(f, limit=5)
    names = [compound_name.display_name(r) for r in rows]
    check(f"{f} 显示名不重复", len(names) == len(set(names)), " / ".join(names))

# 氘代内标与砷脂质：core.py 补了 D/As 两个元素才能算质量
print("\n8e. 显示名规则：俗名要保留，不能被缩写顶掉")
# 🚨 2026-12-23 晚的坑：第一版 display_name 是「alias 比 name 短就用 alias」，
# 结果 `cholesterol`（11 字符）被显示成 `ST 27:1;O`（10 字符，更短）——
# 名字反而更难懂了。缩写的价值是「把 60 字符的 IUPAC 名变可读」，
# 不是「替换已有俗名」。
_DISP = [
    # (分子式, 必须出现的显示名, 说明)
    ("C27H46O", "cholesterol", "胆固醇：俗名不能被 ST 27:1;O 顶掉"),
    ("C16H32O2", "hexadecanoic acid", "棕榈酸：俗名保留，不用 FA 16:0"),
    ("C29H50O2", "α-tocopherol", "维生素E：俗名保留（注意希腊字母 α）"),
    ("C6H13NO2", "L-leucine", "亮氨酸：俗名保留"),
    # 🚨 C6H12O4 是「生化身份 > 结构归类」的典型
    # LIPID MAPS 把甲羟戊酸归为羟基脂肪酸（MAIN_CLASS 确实是
    # Fatty Acids and Conjugates，CHEBI_ID 17710 也对），别名 `FA 6:0;O2`。
    # 技术上没错，但对代谢组学来说「甲羟戊酸」（胆固醇合成关键中间体）
    # 远比「6 碳二羟基脂肪酸」有信息量。
    # ⚠️ 实际库里是 `(R)-mevalonic acid`（带立体标记的小写俗名），
    #    不是首字母大写的 `Mevalonic acid` —— 断言按实际数据写。
    ("C6H12O4", "(R)-mevalonic acid", "甲羟戊酸：具体俗名不能被 FA 6:0;O2 顶掉"),
    # 反过来：编码式名必须换成缩写
    ("C42H82NO8P", "PC 34:1", "PC 34:1：IUPAC 名太长要换缩写"),
    ("C55H100O6", "TG 52:3", "TG 52:3：编码式名要换缩写"),
    ("C39H79N2O6P", "SM 34:1", "SM 34:1：编码式名要换缩写"),
]
for f, want, note in _DISP:
    rows = compound_name.lookup(f, limit=5)
    names = [compound_name.display_name(r) for r in rows]
    check(f"{note}", want in names, " / ".join(names)[:60])

print("\n8f. 同分子式下显示名不重复（同一物质不能占两个槽）")
# 🚨 2026-12-23 晚：`C42H82NO8P` 的 top5 里同时有
#    `phosphatidylethanolamine (18:0/19:1)` 和 `PE 37:1` —— 同一物质，
#    18+19=37、0+1=1。原因是前者 alias 为空，构建时按 alias 去重抓不到。
#    改成在查询层按「最终显示名」去重。
for f in ("C42H82NO8P", "C39H76NO8P", "C55H100O6", "C26H52NO7P",
          "C49H94O6", "C43H81O13P"):
    rows = compound_name.lookup(f, limit=5)
    names = [compound_name.display_name(r) for r in rows]
    check(f"{f} 显示名无重复", len(names) == len(set(names)), " / ".join(names)[:64])

print("\n8g. src 标记必须准确（不能把 ChEBI 的条目标成 LIPID MAPS）")
# 🚨 合并重复项时如果把 src 也从被丢弃的那条搬过来，
#    `sphingomyelin 34:1`（ChEBI 收录）会被标成 LIPID MAPS —— 出处错了。
_rows = compound_name.lookup("C39H79N2O6P", limit=5)
_sm = [r for r in _rows if compound_name.display_name(r) == "SM 34:1"]
check("C39H79N2O6P 的 SM 34:1 不存在或被正确标注",
      (not _sm) or _sm[0]["src"] != "LM",
      (_sm[0]["src"] or "(ChEBI)") if _sm else "未出现")

print("\n8d. 特殊元素（氘代内标 / 砷脂质）")
from core import parse_formula, monoisotopic_mass
for f, note in [("C16H29D3O2", "氘代棕榈酸 d3"),
                ("C19H37O3As", "砷脂质")]:
    try:
        mz = monoisotopic_mass(parse_formula(f))
        check(f"{f}（{note}）能算质量", mz > 0, f"{mz:.4f}")
    except Exception as e:
        check(f"{f}（{note}）能算质量", False, str(e))

print("\n9. 中文名（2026-12-23 新增）")
# 🚨 这一节守的是「用户看到的化合物名对不对」。
#    中文名出错的代价比英文名更大 —— 用户会直接拿它去写报告、
#    去检索，错了他自己发现不了。
#
# 9a. 金标准：这几个名字是代谢组学报告里的标准写法，不能变
_GOLD = [
    ("C9H11NO3", "酪氨酸"),      # 氨基酸
    ("C16H32O2", "棕榈酸"),      # 脂肪酸（不是「十六烷酸」）
    ("C6H8O7", "柠檬酸"),        # TCA
    ("C4H6O4", "琥珀酸"),        # TCA（不是「丁二酸」）
    ("C6H12O6", "葡萄糖"),       # 糖
    ("C10H16N5O13P3", "三磷酸腺苷"),   # 核苷酸
    ("C27H46O", "胆固醇"),
    ("C21H28N7O14P2", "烟酰胺腺嘌呤二核苷酸"),   # NAD+
    ("C5H5N5", "腺嘌呤"),
    ("C3H7NO2", "丙氨酸"),
]
for f, want in _GOLD:
    rows = compound_name.lookup(f, limit=1)
    got = compound_name.zh_name(rows[0]) if rows else ""
    check(f"{f} 首位中文名 = {want}", got == want, got or "(无)")

# 9b. 🚨 历史事故回归：一个 ChEBI ID 在 Wikidata 上对应多个实体，
#     按顺序取第一条会把 L-天冬酰胺标成「氧化三甲胺」。
#     修法是拿库里的英文名裁决。这条必须一直绿。
for cid, en, want in [
    ("17196", "L-asparagine", "天冬酰胺"),      # 曾是「氧化三甲胺」
    ("17115", "L-serine", "丝氨酸"),            # 曾是「丝氨酸」但靠单候选撞对
]:
    got = compound_name.zh_name({"id": cid, "name": en})
    check(f"CHEBI:{cid}（{en}）= {want}，不能张冠李戴",
          got == want, got or "(无)")

# 9c. 不能张冠李戴：urea-1-carboxylate 不是尿素
check("urea-1-carboxylate 不能标成「尿素」",
      compound_name.zh_name({"id": "15832",
                             "name": "urea-1-carboxylate"}) != "尿素",
      compound_name.zh_name({"id": "15832",
                             "name": "urea-1-carboxylate"}) or "(无)")
check("urea 才是「尿素」",
      compound_name.zh_name({"id": "16199", "name": "urea"}) == "尿素",
      compound_name.zh_name({"id": "16199", "name": "urea"}))

# 9d. D-/L- 必须区分（不能都显示成同一个中文名）
#
# ⚠️ 这里**按名字在库里查 ID**，不硬写 ID（2026-12-23 教训）
#    我一开始写 `{"id": "402", "name": "D-alanine"}` —— 402 是凭记忆猜的，
#    真实是 15570，于是测试自己报了个假失败，浪费一轮排查。
#    凡是「库里真实存在的东西」，都要从库里取，不能靠我记。
_rows_d = [r for r in compound_name.lookup("C3H7NO2", limit=20)
           if r.get("name") == "D-alanine"]
_rows_l = [r for r in compound_name.lookup("C3H7NO2", limit=20)
           if r.get("name") == "L-alanine"]
_d = compound_name.zh_name(_rows_d[0]) if _rows_d else ""
_l = compound_name.zh_name(_rows_l[0]) if _rows_l else ""
check("D-丙氨酸和 L-丙氨酸的中文名不同且都不为空",
      _d and _l and _d != _l, f"{_d or '(空)'} vs {_l or '(空)'}")

# 9e. 出处标注：手工核对的要能认出来
for f in ("C9H11NO3", "C6H8O7"):
    rows = compound_name.lookup(f, limit=1)
    org = compound_name.zh_origin(rows[0]) if rows else ""
    check(f"{f} 中文名标注为人工核对", org == "manual", org or "(无)")

# 9f. 不做机器翻译：没有中文名的必须返回空串，不能编
_none = compound_name.zh_name({"id": "999999999", "name": "not-a-real-id"})
check("查不到的 ID 返回空串（不编名字）", _none == "", repr(_none))

# 9g. 繁体/台湾译法必须清掉
_zh_all = compound_name._load_zh()
_bad_chars = ["醯", "蘇", "葉", "穀", "麥", "鹽", "羥", "醣"]
_found = [c for c in _bad_chars if any(c in v for v in _zh_all.values())]
check("中文名表里没有繁体/台湾译法用字", not _found, str(_found))

print()
print("=" * 70)
print(f"结果：{_ok} 通过 / {_fail} 失败")
print("=" * 70)
sys.exit(1 if _fail else 0)
