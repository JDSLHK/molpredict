# -*- coding: utf-8 -*-
"""脂质补充库：LIPID MAPS LMSD → 并进 data/compounds.json.gz

为什么必须单独补脂类
------------------
ChEBI 收 47463 个分子式，但脂质是最弱的一环。实测：

    C42H82NO8P（PC 34:1）  → ChEBI 只给了 5 条，头一条是
                              `1-hexadecanoyl-2-(9Z-octadecenoyl-sn-glycero-3-phosphocholine`
                              50 多个字符，界面放不下，而且不是脂质组学的说法。
    C55H100O6（TG 52:3）   → ChEBI 给 `triacylglycerol 52:3`，勉强能用。

脂质组学里写的是 **`PC 34:1` / `TG 52:3` / `Cer 34:1;O2`**，
这是行业标准写法，比 IUPAC 长名有用得多。LIPID MAPS 的 ABBREVIATION
字段正好是这个格式。

数据来源与许可
------------
  LIPID MAPS LMSD（LIPID_MAPS_STRUCTURE_DATABASE）
  **CC BY 4.0**（可商用，需署名）
  https://lipidmaps.org/
  随软件分发时在「关于」里写明来源即可（见 _LICENSE）。

  下载有反爬：直连 403，必须带 User-Agent + Referer。
  见 download_lmsd()。

⚠️ **没有用 COMP_DB。** 那个文件有 64891 条脂质「缩写」，看着很全，
   但它是**理论组合展开**的产物（每个 headgroup × 所有碳数/双键组合），
   唯一分子式 37994 个，其中 31859 个是 ChEBI 没有的。这些组合里
   绝大多数在自然界没被观测到过。按「可靠性优先」的要求（泰哥原话：
   「一定要保证毕竟可靠」），只接有真实结构记录的 LMSD SDF。

排序：脂质怎么排「最可能」
------------------------
ChEBI 用的 KEGG 编号在这里行不通 —— LMSD 只有 4.7% 的记录带 KEGG_ID。
脂质的「常见程度」在数据里没有直接字段，所以用三层代理信号：

  ① **头部基团常见度**：PC/PE/TG/ST 是脂质组学主目标，
     PIM6/Am-Hex-PE 这些是稀有植物/微生物脂质。
     依据是 COMP_DB 和常规脂质组学方法的 headgroup 覆盖范围。
  ② **氧化度低优先**：`PC 34:1` 比 `PC 34:1;O4` 常见得多，
     羟基化/过氧化产物是次要目标。
  ③ **碳数在 30~50 之间优先**：这是哺乳动物脂质的主峰区间，
     太短（C10）太长（C90）都是特殊来源。

⚠️ 这三条都是**启发式**，不是实验数据。所以界面必须说清楚
   「这只是常见程度排序，不是鉴定结论」。

去重：为什么只认 CHEBI_ID
----------------------
`TG 52:3`（LMSD）和 `triacylglycerol 52:3`（ChEBI）是同一物质。
如果各自占一个候选槽，等于浪费两个位置。

桥接办法：LMSD 记录带 `CHEBI_ID` 字段（28.8% 有）。
用它对 ChEBI 的 `id` 做**精确匹配**，命中就把缩写挂成别名。

🚨 不能用「碳数串 + headgroup 英文词」做模糊匹配（2026-12-23 验证过）
   `WE 26:0` 和 `fatty acid 26:0` 分子式相同、碳数串也相同，
   但蜡酯和脂肪酸是两类物质。模糊匹配会误判 353 组。
   脂质里「同分子式不同类别」太常见（脂肪酸 vs 脂肪醇 vs 蜡酯），
   只有 CHEBI_ID 这种外部权威映射能信。
"""
from __future__ import annotations

import collections
import csv
import gzip
import io
import json
import os
import re
import sys
import zipfile

try:
    sys.stdout.reconfigure(encoding="utf-8")
except Exception:
    pass

_ROOT = os.path.dirname(os.path.abspath(__file__))
SRC = os.path.join(_ROOT, "data", "_lipidmaps")

_SDF_ZIP = "LMSD_sdf.zip"
_SDF_INNER = "LMSD_sdf/LMSD.sdf"

_URL_SDF = "https://lipidmaps.org/download/files/LMSD_sdf.zip"

_LICENSE = ("CC BY 4.0 — 可商用，需署名 "
            "https://lipidmaps.org/ （LIPID MAPS LMSD）")

# ── 从 SDF 里要的字段（其余跳过，省内存） ───────────────────────────
_FIELDS = {
    "LM_ID", "COMMON_NAME", "SYSTEMATIC_NAME", "FORMULA", "EXACT_MASS",
    "CATEGORY", "MAIN_CLASS", "SUB_CLASS", "CLASS_LEVEL4",
    "ABBREVIATION", "CHEBI_ID", "KEGG_ID",
}

# ── 分子式合法性 ─────────────────────────────────────────────────
_FORMULA_OK = re.compile(r"^(?:[A-Z][a-z]?\d*)+$")
# 与 core.py 的 MONO 保持同步。As 是砷脂质（42 条），D 是氘代内标（219 条）。
# 这两个 2026-12-23 接脂质时才补进 core.py。
_ELEMENTS = set("C H N O P S F Cl Br I Si B Se Na K Ca Mg Fe Zn Cu Mn "
                "As D".split())
# 脂质分子可以很大（TG 能到 C90），但 200 个原子已经覆盖到
# 六聚体神经酰胺糖脂级别。再往上不是 LC-MS 目标物。
_MAX_ATOMS = 250

# ── 类别映射：MAIN_CLASS → 中文 ────────────────────────────────────
# 🚨 为什么不复用 ChEBI 的 is_a 类别（2026-12-23 实测）
# ------------------------------------------------------
# ChEBI 把脂质归得很奇怪：
#     phosphatidylcholine 34:1  → 【季铵盐】  ← 因为胆碱头有 N+(CH3)3
#     phosphatidylserine 34:1   → 【氨基酸】  ← 因为丝氨酸头是氨基酸
#     triacylglycerol 52:3      → 【脂质】    ← 这个还行
# 对脂质组学用户来说，「季铵盐」完全不是他要的信息，
# 他要的是「这是 PC 还是 PE」。所以脂质走 LIPID MAPS 自己的
# 8 大类 + MAIN_CLASS 层级，映射到中文短名。
_CAT_CN = {
    "Fatty Acyls [FA]": "脂肪酸类",
    "Glycerophospholipids [GP]": "甘油磷脂",
    "Glycerolipids [GL]": "甘油酯",
    "Polyketides [PK]": "聚酮",
    "Sphingolipids [SP]": "鞘脂",
    "Sterol Lipids [ST]": "固醇脂",
    "Prenol Lipids [PR]": "异戊烯醇脂",
    "Saccharolipids [SL]": "糖脂",
}

# MAIN_CLASS → 更具体的中文名。比 CATEGORY 有用得多：
# 「甘油磷脂」还是太笼统，用户要知道是 PC 还是 PE。
# 键是去掉 [GP01] 后缀的英文名。
_MAIN_CN = {
    # 甘油磷脂（脂质组学主战场）
    "Glycerophosphocholines": "磷酸胆碱",
    "Glycerophosphoethanolamines": "磷酸乙醇胺",
    "Glycerophosphoserines": "磷酸丝氨酸",
    "Glycerophosphoglycerols": "磷酸甘油",
    "Glycerophosphoinositols": "磷酸肌醇",
    "Glycerophosphates": "磷脂酸",
    "Glycerophosphoglycerophosphoglycerols": "心磷脂",
    "Glycerophosphoinositolglycans": "磷酸肌醇聚糖",
    "Glycerophosphoethanolamine glycans": "磷酸乙醇胺聚糖",
    "Oxidized glycerophospholipids": "氧化甘油磷脂",
    "CDP-Glycerols": "CDP-甘油",
    "Glycosylglycerophospholipids": "糖基甘油磷脂",
    "Glycerophosphonocholines": "膦酰胆碱",
    "Glycerophosphonoethanolamines": "膦酰乙醇胺",
    # 甘油酯
    "Triradylglycerols": "甘油三酯",
    "Diradylglycerols": "甘油二酯",
    "Monoradylglycerols": "甘油单酯",
    "Glycosyldiradylglycerols": "糖基甘油二酯",
    "Glycosylmonoradylglycerols": "糖基甘油单酯",
    "Betaine diradylglycerols": "甜菜碱甘油二酯",
    "Betaine monoradylglycerols": "甜菜碱甘油单酯",
    # 鞘脂
    "Ceramides": "神经酰胺",
    "Phosphosphingolipids": "鞘磷脂",
    "Sphingoid bases": "鞘氨醇碱",
    "Neutral glycosphingolipids": "中性鞘糖脂",
    "Acidic glycosphingolipids": "酸性鞘糖脂",
    "Phosphonosphingolipids": "膦酰鞘脂",
    # 固醇
    "Sterols": "固醇",
    "Steroids": "类固醇",
    "Bile acids and derivatives": "胆汁酸",
    "Secosteroids": "开环甾体",
    "Steroid conjugates": "类固醇结合物",
    # 脂肪酸类
    "Fatty Acids and Conjugates": "脂肪酸",
    "Fatty esters": "脂肪酸酯",
    "Eicosanoids": "类花生酸",
    "Docosanoids": "二十二碳烷酸类",
    "Octadecanoids": "十八碳烷酸类",
    "Fatty amides": "脂肪酰胺",
    "Fatty alcohols": "脂肪醇",
    "Fatty aldehydes": "脂肪醛",
    "Fatty acyl glycosides": "脂肪酰糖苷",
    "Fatty ethers": "脂肪醚",
    "Fatty nitriles": "脂肪腈",
    "Hydrocarbons": "烃类",
    "Oxygenated hydrocarbons": "含氧烃",
    # 异戊烯醇 / 聚酮 / 糖脂
    "Isoprenoids": "异戊烯醇",
    "Quinones and hydroquinones": "醌类",
    "Polyprenols": "多萜醇",
    "Hopanoids": "藿烷类",
    "Flavonoids": "黄酮类",
    "Aromatic polyketides": "芳香聚酮",
    "Phenolic lipids": "酚脂",
    "Macrolides and lactone polyketides": "大环内酯",
    "Acyltrehaloses": "酰基海藻糖",
}

# ── headgroup 常见度（排序主键） ───────────────────────────────────
# 数值越小越常见，按脂质组学常规方法的覆盖顺序排。
#
# 🚨 不能全给成同一档（2026-12-23 实测教训）
# -----------------------------------------
# 第一版把 PC/PE/TG/ST/DG/SM 全算「一线」= 0，结果 C42H82NO8P（PC 34:1）
# 排出来是 `PE 37:1` 第一、PC 34:1 第二 —— 两个是同分异构体，MS1 分不开，
# 但 PC 在几乎所有脂质组学方法里都是最主要的目标，PE 次之。
# 同一档内必须有先后，否则等于没排。
_HG_RANK = {
    # PC 是绝大多数脂质组学方法的第一目标（丰度最高、离子化最好）
    "PC": 0,
    # 常规 panel 必测
    "PE": 1, "TG": 1, "ST": 1,
    # 常规 panel 常测
    "PS": 2, "PI": 2, "PG": 2, "PA": 2, "DG": 2, "SM": 2, "Cer": 2,
    "FA": 2,
    # 靶向方法里才会测
    "CL": 3, "LPC": 3, "LPE": 3, "LPS": 3, "LPG": 3, "LPI": 3, "LPA": 3,
    "CE": 3, "MG": 3, "HexCer": 3, "SHexCer": 3, "Hex2Cer": 3, "CerP": 3,
    "SPB": 3, "CAR": 3, "WE": 3, "SFE": 3, "CoA": 3, "NAE": 3, "FOH": 3,
    "FAL": 3, "ACer": 3, "CerPE": 3, "IPC": 3, "CDP-DG": 3,
    "MGDG": 3, "DGDG": 3, "SQDG": 3, "DGTS": 3, "DGTA": 3, "DGCC": 3,
    # 稀有 / 特殊来源（植物、微生物、病理氧化产物）
    "PIM1": 4, "PIM2": 4, "PIM3": 4, "PIM4": 4, "PIM5": 4, "PIM6": 4,
    "PIP": 4, "PIP2": 4, "PIP3": 4, "LBPA": 4, "MIPC": 4, "M(IP)2C": 4,
    "BMP": 4, "PT": 4, "PEth": 4, "NA": 4, "NAT": 4, "NAGly": 4,
    "FAHFA": 4, "Am-Hex-PE": 4, "As-PL": 4,
}
_HG_RANK_DEFAULT = 5

# 碳数「主峰区间」（哺乳动物脂质）。落在区间内优先。
_C_RANGE = (30, 52)

# ── ChEBI 的「类别词 + N:M」编码式名 → 脂质组学缩写前缀 ──────────────
# 🚨 为什么需要这张表（2026-12-23，这是脂质接入的第二个关键补丁）
# ---------------------------------------------------------------
# 第一版只给「能桥到 ChEBI id」的脂质挂别名。但实测发现 C55H100O6
# （TG 52:3）这类分子式，ChEBI 自己已经占满 5 个槽：
#
#     1. triacylglycerol 52:3              ← 这就是 TG 52:3
#     2. 1-palmitoyl-2-linoleoyl-3-oleoyl-sn-glycerol
#     3. TG(18:2/16:0/18:1)
#     4. TG(18:2/18:1/16:0)
#     5. triacylglycerol 16:1_18:1_18:1
#
# 脂质条目挤不进去，于是 `TG 52:3` 这个缩写**完全看不到** ——
# 而第 1 条明明就是同一物质，只是写成了全称。
#
# 解决办法：ChEBI 里凡是名字形如「<类别词> <N:M>」的，把类别词换成
# 缩写前缀，直接挂成 alias。这样第 1 条显示成 `TG 52:3`，
# 既不用新占槽，又让缩写可用。
#
# 表里左侧是 ChEBI 的小写类别词，右侧是缩写前缀。
# 注意 `phophatidylethanolamine` 是 EBI 数据里的**拼写错误**
# （少了 s），实测有 2 条，也一并兼容 —— 不修它就永远匹配不上。
_CHEBI_WORD2AB = {
    "triacylglycerol": "TG",
    "diacylglycerol": "DG",
    "monoacylglycerol": "MG",
    "phosphatidylcholine": "PC",
    "phosphatidylethanolamine": "PE",
    "phophatidylethanolamine": "PE",          # EBI 拼写错误，兼容
    "phosphatidylserine": "PS",
    "phosphatidylglycerol": "PG",
    "phosphatidylinositol": "PI",
    "phosphatidic acid": "PA",
    "phosphatidylglycerol phosphate": "PGP",
    "sphingomyelin": "SM",
    "ceramide": "Cer",
    "glucosylceramide": "GlcCer",
    "galactosylceramide": "GalCer",
    "lactosylceramide": "LacCer",
    "fatty acid": "FA",
    "fatty acid anion": "FA",
    "fatty alcohol": "FOH",
    "fatty aldehyde": "FAL",
    "wax ester": "WE",
    "cholesterol ester": "CE",
    "monogalactosyldiacylglycerol": "MGDG",
    "digalactosyldiacylglycerol": "DGDG",
    "sulfoquinovosyldiacylglycerol": "SQDG",
    "lysophosphatidylcholine": "LPC",
    "lysophosphatidylethanolamine": "LPE",
    "lysophosphatidylserine": "LPS",
    "lysophosphatidylglycerol": "LPG",
    "lysophosphatidylinositol": "LPI",
    "lysophosphatidic acid": "LPA",
    "lysophosphatidate": "LPA",
    "dimethylphosphatidylethanolamine": "PE-NMe2",
    "monomethylphosphatidylethanolamine": "PE-NMe",
    "ceramide phosphonoethanolamine": "CerPE",
}

# 匹配「<小写词> <N:M>[;O<n>]」且 N:M 必须是名字结尾
_CHEBI_CODE_RE = re.compile(
    r"^([a-z][a-z\-\s]*?)\s+(\d+:\d+)(?:;O(\d+))?\s*$")

# 匹配「<词/缩写>(<链组成>)」—— 链组成在末尾括号里
#   phosphatidylethanolamine (18:0/19:1)  → 词 + (18:0/19:1)
#   TG(16:0/14:0/16:0)                    → 缩写 + (16:0/14:0/16:0)
#   PC(16:0/18:1)                         → 已经是缩写，不需要转换
#
# 🚨 为什么需要这条（2026-12-23 晚发现）
# ------------------------------------
# 实测 `C42H82NO8P` 的 top5 里同时出现：
#     3. phosphatidylethanolamine (18:0/19:1)   [磷酸乙醇胺]
#     5. PE 37:1                                 [磷酸乙醇胺]
# **这两个是同一物质** —— 18+19=37、0+1=1。5 个槽位被同一物质占了 2 个，
# 白白浪费一个候选位。
#
# 链组成是 ChEBI 名字里**已经明写的信息**，把碳数和双键数加起来就是标准的
# 脂质组学缩写，不是我们编的。所以这条路是可靠的。
#
# ⚠️ 但**求和有陷阱**，下面这几种一律拒绝转换（宁可查不到缩写，不要给错）：
#     P-16:0 / O-16:0   缩醛磷脂 / 烷基醚磷脂 —— 缩写写法不同（P-/O- 前缀
#                       要保留，且 P- 的分子式少两个 H）
#     d18:1 / t18:0     鞘氨醇碱基的 d/t 标记 —— 隐含氧化度 ;O<n> 语义
#     i-17:0 / ai-17:0  异构脂肪酸（iso / anteiso）—— 碳数不能简单相加
#     2-OH-26:0         羟基脂肪酸 —— 多一个 O
#     (2Z,4Z)           双键构型 —— 不影响碳数，去掉即可（这个可以处理）
#     n9 / n-9          双键位置 —— 不影响碳数，去掉即可（这个可以处理）
_CHAIN_PAREN_RE = re.compile(r"\(([^()]*)\)\s*$")

# 单条链：允许可选的 P-/O- 前缀、可选的 d/t/i/ai 前缀 —— 但**一旦出现
# 就整体放弃**，所以这里只是用来"识别并拒绝"，不是用来解析的。
_CHAIN_TOKEN = re.compile(
    r"^(P-|O-|p-|o-)?\s*(d|t|i|ai|m|Di)?\s*(\d{1,2}):(\d{1,2})\s*$", re.I)

# 缩写前缀 → 正确类别。用于**纠正** ChEBI 对脂质的误判。
#
# 🚨 为什么必须纠正（2026-12-23 实测）
# --------------------------------
# ChEBI 按结构本体分类，脂质的结果全错：
#     phosphatidylcholine 34:1  → 【季铵盐】  ← 因为胆碱头有 N+(CH3)3
#     phosphatidylserine 34:1   → 【氨基酸】  ← 因为丝氨酸头是氨基酸
#     cholesterol ester         → 【酯】      ← 丢掉了「固醇」这个关键信息
# 对脂质组学用户来说，「季铵盐」不是他要的信息，他要的是「这是 PC」。
# 所以只要这个条目是脂质（有脂质缩写前缀），就用缩写推出来的类别覆盖。
_AB_CLASS = {
    "PC": "磷酸胆碱", "PE": "磷酸乙醇胺", "PS": "磷酸丝氨酸",
    "PG": "磷酸甘油", "PI": "磷酸肌醇", "PA": "磷脂酸",
    "PGP": "磷脂酰甘油磷酸", "CL": "心磷脂",
    "LPC": "溶血磷酸胆碱", "LPE": "溶血磷酸乙醇胺",
    "LPS": "溶血磷酸丝氨酸", "LPG": "溶血磷酸甘油",
    "LPI": "溶血磷酸肌醇", "LPA": "溶血磷脂酸",
    "PE-NMe": "单甲基磷酸乙醇胺", "PE-NMe2": "二甲基磷酸乙醇胺",
    "TG": "甘油三酯", "DG": "甘油二酯", "MG": "甘油单酯",
    "SM": "鞘磷脂", "Cer": "神经酰胺", "CerPE": "神经酰胺磷酸乙醇胺",
    "GlcCer": "葡萄糖神经酰胺", "GalCer": "半乳糖神经酰胺",
    "LacCer": "乳糖神经酰胺", "HexCer": "己糖神经酰胺",
    "SPB": "鞘氨醇碱",
    "FA": "脂肪酸", "FOH": "脂肪醇", "FAL": "脂肪醛",
    "WE": "蜡酯",
    # 🚨 SFE 不是「固醇酯」（2026-12-23 修正）
    # ------------------------------------
    # 我一开始按字面猜成 sterol fatty acid ester，写成「固醇酯」。
    # 实测 LMSD 里 `SFE 16:0` 的分子式是 C16H32O2、MAIN_CLASS 是
    # Fatty esters [FA07]、真名是 Butyl dodecanoate（十二酸丁酯）——
    # 它其实是 **Simple Fatty acid Ester（简单脂肪酸酯）**，
    # 即短链醇和脂肪酸形成的酯。固醇酯是 CE / SE，分子量 600+。
    # 猜错的后果：棕榈酸（C16H32O2）第 2 位显示成「固醇酯」，
    # 化学上根本说不通（固醇酯不可能是 C16）。
    "SFE": "脂肪酸酯",
    "CE": "胆固醇酯",
    "CAR": "酰基肉碱", "CoA": "脂酰辅酶A", "NAE": "N-酰基乙醇胺",
    "ST": "固醇", "STL": "固醇",
    "MGDG": "单半乳糖甘油二酯", "DGDG": "双半乳糖甘油二酯",
    "SQDG": "硫代异鼠李糖甘油二酯",
    "PIP": "磷酸肌醇磷酸", "LBPA": "溶血双磷脂酸",
    "FAHFA": "羟基脂肪酸支链脂肪酸酯",
}

# 「这个类别名说明是脂质」的判定用：凡是上面这些值都算
_LIPID_CLASSES = set(_AB_CLASS.values()) | {"脂质", "聚酮", "糖脂"}


def _class_from_alias(alias: str) -> str:
    """从缩写前缀推类别：`PC 34:1` → `磷酸胆碱`。推不出返回 ""。"""
    if not alias:
        return ""
    head = alias.split()[0].split("(")[0]
    return _AB_CLASS.get(head, "")


# ── 按名字里的英文词直接定类别（补充 _chebi_name_to_ab 覆盖不到的写法）──
# 🚨 为什么还需要这一条（2026-12-23）
# --------------------------------
# `_chebi_name_to_ab` 只认「类别词 + 纯 N:M 结尾」的形式，但 ChEBI 里
# 还有两种常见写法它匹配不到：
#     phosphatidylcholine (16:0/18:1)                    ← 括号里有链细节
#     1-oleoyl-2-palmitoyl-sn-glycero-3-phosphocholine   ← 完整 IUPAC 名
# 结果这些条目保留着 ChEBI 的原始类别（`季铵盐`），在界面一行摘要里
# 和第 1 条的「磷酸胆碱」并列显示成「磷酸胆碱、季铵盐」—— 自相矛盾。
#
# 所以再按「名字里出现的关键词」兜一层。顺序很重要：先具体后笼统，
# 避免 `lysophosphatidylcholine` 被 `phosphatidylcholine` 抢先匹配。
_WORD_CLASS = [
    ("lysophosphatidylcholine", "溶血磷酸胆碱"),
    ("lysophosphatidylethanolamine", "溶血磷酸乙醇胺"),
    ("lysophosphatidylserine", "溶血磷酸丝氨酸"),
    ("lysophosphatidylglycerol", "溶血磷酸甘油"),
    ("lysophosphatidylinositol", "溶血磷酸肌醇"),
    ("lysophosphatidic", "溶血磷脂酸"),
    ("sphingomyelin", "鞘磷脂"),
    ("glucosylceramide", "葡萄糖神经酰胺"),
    ("galactosylceramide", "半乳糖神经酰胺"),
    ("lactosylceramide", "乳糖神经酰胺"),
    ("ceramide", "神经酰胺"),
    ("phosphatidylcholine", "磷酸胆碱"),
    ("phosphocholine", "磷酸胆碱"),
    ("phosphatidylethanolamine", "磷酸乙醇胺"),
    ("phosphoethanolamine", "磷酸乙醇胺"),
    ("phosphatidylserine", "磷酸丝氨酸"),
    ("phosphatidylglycerol", "磷酸甘油"),
    ("phosphatidylinositol", "磷酸肌醇"),
    ("phosphatidic acid", "磷脂酸"),
    ("cardiolipin", "心磷脂"),
    ("triacylglycerol", "甘油三酯"),
    ("triglyceride", "甘油三酯"),
    ("diacylglycerol", "甘油二酯"),
    ("monoacylglycerol", "甘油单酯"),
    ("monogalactosyldiacylglycerol", "单半乳糖甘油二酯"),
    ("digalactosyldiacylglycerol", "双半乳糖甘油二酯"),
]


def _class_from_name(name: str) -> str:
    """按 ChEBI 名字里的英文关键词定类别。查不到返回 ""。"""
    low = (name or "").lower()
    for kw, cls in _WORD_CLASS:
        if kw in low:
            return cls
    return ""


def _dedup_key(row: dict) -> str:
    """去重用的「同一物质」键。

    取 alias 去掉 `;O<n>` 氧化度后缀 —— 理由见 ①d 的注释：
    `SM 34:1`（ChEBI 写法）和 `SM 34:1;O2`（LMSD 写法）是同一物质。
    没有 alias 的返回 ""（不参与去重，因为无法判断是否同一物）。
    """
    ab = row.get("alias") or ""
    if not ab:
        return ""
    return re.sub(r";O\d+$", "", ab).strip()


def _hg_of(abbrev: str) -> str:
    """从缩写里取 headgroup：`PC 34:1` → `PC`，`Hex(3)-Cer 40:1` → `Hex`。"""
    if not abbrev:
        return ""
    head = abbrev.split()[0]
    # Hex(3)-Cer / M(IP)2C 这类带括号的，取括号前
    return head.split("(")[0]


def _ox_of(abbrev: str) -> int:
    """氧化度：`PC 34:1;O2` → 2，没有 ;O 后缀 → 0。"""
    m = re.search(r";O(\d+)", abbrev or "")
    return int(m.group(1)) if m else 0


def _carbon_of(abbrev: str) -> int:
    """总碳数：`PC 34:1` → 34，`Cer 34:1;O2` → 34。"""
    m = re.search(r"\b(\d+):\d+", abbrev or "")
    return int(m.group(1)) if m else 0


def _formula_ok(f: str) -> bool:
    """分子式能不能被 core.py 算质量。"""
    if not f or not _FORMULA_OK.fullmatch(f):
        return False
    comp = re.findall(r"([A-Z][a-z]?)(\d*)", f)
    if not comp:
        return False
    total = 0
    for el, n in comp:
        if el not in _ELEMENTS:
            return False
        total += int(n) if n else 1
    return 0 < total <= _MAX_ATOMS


def download_lmsd(force: bool = False) -> str:
    """下载 LMSD_sdf.zip 到 data/_lipidmaps/。

    🚨 必须带 User-Agent + Referer（2026-12-23 踩坑）
    ------------------------------------------------
    直连 `https://lipidmaps.org/download/files/LMSD_sdf.zip` 会 403；
    加了 User-Agent 还是 403；再加上 `Referer: https://lipidmaps.org/download`
    才放行。这是典型的来源校验，不是证书问题。
    （镜像站 lipidmaps.babraham.ac.uk 有证书链问题，且会 302 回主站，
      别用。）
    """
    import urllib.request

    os.makedirs(SRC, exist_ok=True)
    dst = os.path.join(SRC, _SDF_ZIP)
    if os.path.exists(dst) and os.path.getsize(dst) > 1e6 and not force:
        print(f"   跳过 {_SDF_ZIP}（已存在 "
              f"{os.path.getsize(dst)/1e6:.1f} MB）")
        return dst

    req = urllib.request.Request(_URL_SDF, headers={
        "User-Agent": ("Mozilla/5.0 (Windows NT 10.0; Win64; x64) "
                       "AppleWebKit/537.36 (KHTML, like Gecko) "
                       "Chrome/120.0 Safari/537.36"),
        "Referer": "https://lipidmaps.org/download",
        "Accept": "*/*",
    })
    print(f"   下载 {_SDF_ZIP}（约 22 MB）…")
    with urllib.request.urlopen(req, timeout=180) as r, open(dst, "wb") as fp:
        total = 0
        while True:
            b = r.read(1 << 20)
            if not b:
                break
            fp.write(b)
            total += len(b)
    print(f"   完成 {total/1e6:.1f} MB")
    return dst


def read_sdf(path: str) -> list[dict]:
    """流式解析 LMSD SDF → 记录列表。

    ⚠️ SDF 格式的两个坑（2026-12-23 都踩过）
    ------------------------------------
    ① **属性名下一行是值，再下一行是空行。** 如果对空行也执行
       `cur[p] = line.strip()`，值会被覆盖成 ''，结果所有字段都是空。
       第一次跑统计时 50651 条记录里「有分子式」的是 0，就是这个原因。
    ② 属性块在 molfile 之后（`M  END` 之后才开始 `> <FIELD>`），
       但用「见到 `> <X>` 就切字段、见到 `$$$$` 就收记录」的状态机
       不用关心这个顺序。
    """
    recs: list[dict] = []
    cur: dict[str, str] = {}
    pending: str | None = None

    with zipfile.ZipFile(path) as z:
        with z.open(_SDF_INNER) as f:
            for raw in f:
                line = raw.decode("utf-8", "replace").rstrip("\r\n")
                if line.strip() == "$$$$":
                    if cur:
                        recs.append(cur)
                    cur, pending = {}, None
                    continue
                m = re.match(r"^>\s*<([A-Za-z_0-9]+)>", line)
                if m:
                    name = m.group(1).upper()
                    pending = name if name in _FIELDS else None
                    continue
                if pending and line.strip():
                    cur[pending] = line.strip()
                    pending = None        # 只取第一行（多行字段只留首行）
    return recs


def build_lipid_entries(chebi_db: dict) -> tuple[dict, dict]:
    """LMSD → 可并入 ChEBI 库的条目。

    返回 (new_entries, aliases)

      new_entries: {分子式: [条目, ...]}   —— 库里没有的新条目
      aliases    : {chebi_id: "PC 34:1"}   —— 桥到已有 ChEBI 候选上的缩写

    条目结构与 ChEBI 侧一致（name/class/stars/kegg/id），
    额外加 `lm`（LIPID MAPS 的 LM_ID）和 `src="LM"` 便于界面区分。
    """
    path = os.path.join(SRC, _SDF_ZIP)
    if not os.path.exists(path):
        # 开发期 zip 直接放在项目根目录也能用，省得为了试一下先搬文件
        alt = os.path.join(_ROOT, _SDF_ZIP)
        if os.path.exists(alt):
            path = alt
    if not os.path.exists(path):
        print(f"   ⚠️ {_SDF_ZIP} 不存在，跳过脂质。")
        print(f"      先跑: python build_lipids.py --download")
        return {}, {}

    print(f"   解析 {os.path.basename(path)} …")
    recs = read_sdf(path)
    print(f"   SDF 记录 {len(recs)} 条")

    # ChEBI 侧 id → (分子式, 条目下标)，用于精确桥
    id2where: dict[str, tuple[str, int]] = {}
    for fml, rows in chebi_db.items():
        for i, r in enumerate(rows):
            rid = r.get("id")
            if rid:
                id2where[rid] = (fml, i)

    # 按 (分子式, 缩写) 分组：同一缩写下可能有多个 sn 异构体
    # （PC 16:0/18:1 和 PC 18:0/16:1 都是 PC 34:1），MS1 分不开，
    # 只能算一个候选。
    groups: dict[tuple[str, str], list[dict]] = collections.defaultdict(list)
    n_bad = n_nof = 0
    for r in recs:
        f = r.get("FORMULA", "")
        if not _formula_ok(f):
            n_bad += 1
            continue
        ab = (r.get("ABBREVIATION") or "").strip()
        if not ab or ab == "-":
            # 无缩写的（30.7%），用 COMMON_NAME 当候选名，按名字分组
            nm = (r.get("COMMON_NAME") or r.get("SYSTEMATIC_NAME") or "").strip()
            if not nm or nm == "-":
                n_nof += 1
                continue
            groups[(f, nm)].append(r)
        else:
            groups[(f, ab)].append(r)

    print(f"   可用分组 {len(groups)} 个"
          f"（分子式不合法 {n_bad} / 无名字 {n_nof} 条被跳过）")

    new_entries: dict[str, list[dict]] = collections.defaultdict(list)
    aliases: dict[str, str] = {}
    n_bridged = 0

    for (f, ab), items in groups.items():
        r0 = items[0]

        # ── 精确桥：任一成员带可命中的 CHEBI_ID 就认为已有该条目 ──
        hit_id = None
        for r in items:
            cid = (r.get("CHEBI_ID") or "").strip()
            if cid and cid != "-" and cid in id2where:
                hit_id = cid
                break
        if hit_id:
            aliases[hit_id] = ab
            n_bridged += 1
            continue

        # ── 新条目：名字用缩写（脂质组学标准写法） ──────────────
        main_full = r0.get("MAIN_CLASS", "")
        main = re.sub(r"\s*\[[A-Z]{2}\d+\]$", "", main_full).strip()
        cls = _MAIN_CN.get(main) or _CAT_CN.get(
            r0.get("CATEGORY", ""), "脂质")

        new_entries[f].append({
            "name": ab,
            "class": cls,
            "stars": 0,           # LMSD 没有星级概念，占位保持结构一致
            "kegg": "",           # 只 4.7% 有 KEGG_ID，不值得引入
            "id": "",             # 无 ChEBI id
            "lm": r0.get("LM_ID", ""),
            "src": "LM",
            # 排序用的内部信号，写出前会删掉
            "_hg": _hg_of(ab),
            "_ox": _ox_of(ab),
            "_c": _carbon_of(ab),
            "_main": main_full,
        })

    print(f"   桥到 ChEBI 已有条目 {n_bridged} 组（缩写挂成别名）")
    print(f"   新增脂质条目 {sum(len(v) for v in new_entries.values())} 条"
          f" / {len(new_entries)} 个分子式")
    return new_entries, aliases


def _sort_key(e: dict) -> tuple:
    """脂质候选的排序键（越小越靠前）。

    见文件头「排序」一节的说明：全部是启发式代理信号。
      ① headgroup 常见度
      ② 氧化度（未修饰优先）
      ③ 碳数是否落在主峰区间
      ④ 缩写短优先（同条件下名字更简洁的通常更常见）
      ⑤ 缩写字典序（保证可复现）
    """
    hg = e.get("_hg", "")
    c = e.get("_c", 0)
    in_range = 0 if _C_RANGE[0] <= c <= _C_RANGE[1] else 1
    return (_HG_RANK.get(hg, _HG_RANK_DEFAULT),
            e.get("_ox", 0),
            in_range,
            len(e.get("name", "")),
            e.get("name", ""))


def _chebi_name_to_ab(name: str) -> str:
    """ChEBI 的「类别词 + N:M」名 → 脂质组学缩写。

    `triacylglycerol 52:3`      → `TG 52:3`
    `sphingomyelin 34:1`        → `SM 34:1`
    `phosphatidylcholine 34:0`  → `PC 34:0`

    不是编码式的（如 `cholesterol`、`1-palmitoyl-...`）返回 ""。
    """
    m = _CHEBI_CODE_RE.match((name or "").strip())
    if not m:
        return ""
    word, nm, ox = m.group(1).strip(), m.group(2), m.group(3)
    prefix = _CHEBI_WORD2AB.get(word)
    if not prefix:
        return ""
    # ChEBI 的 `sphingomyelin 34:1` 其实对应 `SM 34:1;O2`（两个氧在
    # 鞘氨醇骨架上）。但**不能替它补 ;O2** —— 补了就成了我们编的信息。
    # 只按 ChEBI 名里实际写的氧化度拼，没有就不写。
    return f"{prefix} {nm}" + (f";O{ox}" if ox else "")


def _sum_chains(inner: str) -> tuple[int, int] | None:
    """把链组成 `18:0/19:1` 求和成 `(37, 1)`。含任何修饰都返回 None。

    拒绝清单见 `_CHAIN_PAREN_RE` 上方的注释 —— 核心原则是
    **能在化学上粗暴相加的只有「纯碳链」**，一旦有 P-/O-/d/t/i-/OH
    就说明这条链带了额外语义，相加会得到错误的缩写。
    """
    s = (inner or "").strip()
    if ":" not in s:
        return None
    tot_c = tot_db = 0
    for part in s.split("/"):
        p = part.strip()
        # 去掉构型尾巴 `(2Z)` / `(2Z,4Z)` / `(5E,7Z)`
        p = re.sub(r"\([^)]*\)\s*$", "", p).strip()
        # 去掉双键位置尾巴 `n9` / `n-9` / `E9` / `e9`
        p = re.sub(r"[neE]-?\d{1,2}$", "", p).strip()
        m = _CHAIN_TOKEN.match(p)
        if not m:
            return None
        pre, dh, cc, db = m.groups()
        if pre or dh:
            return None          # 缩醛/烷基醚/鞘基/异构 —— 不猜
        tot_c += int(cc)
        tot_db += int(db)
    if tot_c <= 0:
        return None
    return tot_c, tot_db


# 双键构型标记：(9Z) / (2Z,4Z) / (5E,7Z)
# ⚠️ 必须在匹配「链组成括号」之前去掉：`phosphatidylcholine (16:0/18:1(9Z))`
#    是嵌套括号，`\(([^()]*)\)$` 匹配不到外层。构型不影响碳数/双键数。
_CONFIG_RE = re.compile(r"\(\s*\d+\s*[ZEze](?:\s*,\s*\d+\s*[ZEze])*\s*\)")


def _paren_name_to_ab(name: str) -> str:
    """「类别词/缩写 + (链组成)」→ 脂质组学缩写。

        phosphatidylethanolamine (18:0/19:1)  → `PE 37:1`（18+19=37, 0+1=1）
        TG(16:0/14:0/16:0)                    → `TG 46:0`
        PC(16:0/18:1)                         → `PC 34:1`（写法归一）

    🚨 `0:0` 不是「一条 0 碳的链」，是**这个位置没有链** —— 也就是溶血磷脂。
       实测 `PE(18:1/0:0)` 的分子式是 C23H46NO7P，比 PE 36:1 少了整整一条
       C18 链，它就是 LPE 18:1。把它转成 `PE 18:1` 是**化学上错误**的
       （PE 18:1 意味着两条链共 18 碳）。所以这里按 0:0 的个数改前缀：
           PC → LPC     PE → LPE     PS → LPS
           PG → LPG     PI → LPI     PA → LPA
       多于一个 0:0 或没有对应的 lyso 前缀，直接放弃转换。

    已经带合法缩写的（`PC(...)`）也算能转换 —— 统一成 `PC 34:1` 空格写法，
    便于和其他条目一起做去重（`SM 34:1` vs `SM 34:1;O2` 那条规则）。
    """
    nm = _CONFIG_RE.sub("", (name or "").strip()).strip()
    m = _CHAIN_PAREN_RE.search(nm)
    if not m:
        return ""
    word = nm[:m.start()].strip().rstrip("(（").strip()
    if not word:
        return ""

    inner = m.group(1)
    # 0:0 = 空缺位置，不是零碳链
    parts = [p.strip() for p in inner.split("/")]
    n_empty = sum(1 for p in parts if re.fullmatch(r"0\s*:\s*0", p))
    res = _sum_chains(inner)
    if not res:
        return ""
    c, db = res
    if c <= 0:
        return ""              # 全 0:0，不成分子

    # 左边是完整类别词（phosphatidylethanolamine）还是缩写（PE / TG）？
    prefix = _CHEBI_WORD2AB.get(word.lower())
    if not prefix:
        prefix = _canon_ab(word) if re.fullmatch(
            r"[A-Za-z][A-Za-z0-9\-]{0,9}", word) else ""
    if not prefix:
        return ""

    if n_empty:
        if n_empty > 1:
            return ""
        lyso = _LYSO_OF.get(prefix)
        if not lyso:
            return ""
        prefix = lyso
    return f"{prefix} {c}:{db}"


# 缩写归一化表。
#
# 🚨 这里只放**确实见过**的写法（2026-12-23 从 ChEBI 实测统计出来的，
#    不是凭想象列的）。之前用「大写开头就认」的宽松规则，结果
#    `Dg(16:0/18:1)`、`Pe(16:0/18:1)`、`GPEtn`、`CPA` 这些不规范写法
#    全被当成合法缩写输出，界面上一堆大小写混乱的名字。
#    现在只有白名单里的才认，认不出就不给别名（宁可少给）。
_AB_CANON = {
    # 甘油酯
    "TG": "TG", "TAG": "TG",
    "DG": "DG", "DAG": "DG",
    "MG": "MG", "MAG": "MG",
    # 甘油磷脂
    "PC": "PC", "PE": "PE", "PS": "PS", "PG": "PG", "PI": "PI", "PA": "PA",
    "PGP": "PGP", "CDP-DG": "CDP-DG",
    # 溶血磷脂（写法很多，都要归到同一个）
    "LPC": "LPC", "LYSO-PC": "LPC", "LYSOPC": "LPC",
    "LPE": "LPE", "LYSO-PE": "LPE", "LYSOPE": "LPE",
    "LPS": "LPS", "LYSO-PS": "LPS",
    "LPG": "LPG", "LYSO-PG": "LPG",
    "LPI": "LPI", "LYSO-PI": "LPI",
    "LPA": "LPA", "LYSO-PA": "LPA", "LYSOPA": "LPA",
    # 鞘脂
    "SM": "SM", "CER": "Cer", "GLCER": "GlcCer", "GALCER": "GalCer",
    # 固醇酯（CE / SE 两种写法）
    "CE": "CE", "SE": "CE", "CHE": "CE",
    # 甜菜碱脂 / 其他
    "DGTS": "DGTS", "DGCC": "DGCC",
    "CL": "CL", "MGDG": "MGDG", "DGDG": "DGDG", "SQDG": "SQDG",
    "PIM1": "PIM1", "PIM2": "PIM2",
}

# 去掉一条链之后该叫什么（0:0 的映射）
# ⚠️ 已经带 lyso 前缀的要映射到自己：`LPA(0:0/16:0)` 不该因为
#    「LPA 找不到 lyso 版本」而被拒绝。
_LYSO_OF = {
    "PC": "LPC", "PE": "LPE", "PS": "LPS", "PG": "LPG",
    "PI": "LPI", "PA": "LPA",
    "LPC": "LPC", "LPE": "LPE", "LPS": "LPS", "LPG": "LPG",
    "LPI": "LPI", "LPA": "LPA",
}


def _canon_ab(ab: str) -> str:
    """缩写归一化。**不在白名单里的一律返回 ""（拒绝转换）。**

    大小写宽松：`Pc` / `pc` / `PC` 都认成 `PC`；返回的是白名单里的正字。
    """
    a = (ab or "").strip()
    if not a:
        return ""
    if a in _AB_CANON:
        return _AB_CANON[a]
    low = a.lower()
    for k, v in _AB_CANON.items():
        if k.lower() == low:
            return v
    return ""



def merge_into(db: dict, new_entries: dict, aliases: dict,
               limit: int = 5) -> dict:
    """把脂质条目并进已有的 {分子式: [条目]} 字典，返回新字典。

    ── 合并策略（2026-12-23 改了三版，这里是第三版） ──────────────
    第一版：脂质无条件插到最前面。
      结果 C16H32O2 → `WE 16:0`（蜡酯）排第一，棕榈酸被压到第二；
           C27H46O  → 三个稀有甾体把胆固醇挤到第四。
      这是**明显错误**：蜡酯和棕榈酸同分子式但丰度差几个数量级。

    第二版：按 headgroup 排，让 PC/PE/TG 占先。
      还是不对：`PC 34:1` 的分子式下，LMSD 里同时有 `PE 37:1`
      （同分异构体），PC 排第一只是碰巧。

    第三版（现在）：**ChEBI 已有候选优先，脂质条目只填空位**。
      理由：ChEBI 收录 = 被 EBI 认定为真实存在的物质，这是最强证据；
      LMSD 里同分子式的其它脂质多半是理论/罕见变体。
      具体规则：
        ① 桥到 ChEBI 的：只挂 `alias`，不占槽（信息已包含）。
        ② ChEBI 候选按原顺序保留。
        ③ 脂质新条目按 _sort_key 排，**填到剩余槽位**。
        ④ 如果 ChEBI 已经占满 5 个，就不加了 —— 宁可少列，
           也不要把有价值的候选挤掉（这是「可靠性优先」的直接后果）。
        ⑤ 例外：ChEBI 一个候选都没有的分子式（纯 LMSD 新增），
           全用脂质条目填。

    ⚠️ 已知代价：像 C42H82NO8P 这种 ChEBI 给了 5 条长 IUPAC 名的，
       脂质条目挤不进去。这时靠 ② 的 alias 起作用 —— 第 2 条
       `phosphatidylcholine 34:1` 会带上 `alias="PC 34:1"`，
       界面上能显示成 `PC 34:1`。信息没丢，只是不作为独立候选。
    """
    out = {}
    for fml, rows in db.items():
        out[fml] = [dict(r) for r in rows]

    # ① 挂别名（这一步不占槽，纯增益）
    n_alias = 0
    for rows in out.values():
        for r in rows:
            rid = r.get("id")
            if rid and rid in aliases:
                r["alias"] = aliases[rid]
                n_alias += 1

    # ①b ChEBI 自己的「类别词 + N:M」名也换缩写（见 _CHEBI_WORD2AB 注释）
    # 这一步解决「ChEBI 槽位占满、脂质缩进不去」的问题：
    # `triacylglycerol 52:3` 直接显示成 `TG 52:3`，不占新槽。
    # ⚠️ 已经有了 alias 的不覆盖 —— LMSD 的官方缩写优先于我们的转换。
    n_code = n_code2 = 0
    for rows in out.values():
        for r in rows:
            if r.get("alias"):
                continue
            ab = _chebi_name_to_ab(r.get("name", ""))
            if ab:
                r["alias"] = ab
                n_code += 1
                continue
            # ①b2 「类别词/缩写 + (链组成)」→ 求碳数得到缩写。
            # 实测 `C42H82NO8P` 的 top5 里 `phosphatidylethanolamine (18:0/19:1)`
            # 和 `PE 37:1` 是同一物质、各占一个槽。这一步把它们合并成一条。
            ab = _paren_name_to_ab(r.get("name", ""))
            if ab:
                r["alias"] = ab
                n_code2 += 1

    # ①c 纠正 ChEBI 对脂质的类别误判（见 _AB_CLASS 注释）
    # 三级兜底，先精确后模糊：
    #   a) 有 alias（LMSD 官方缩写或 ChEBI 编码名转换）→ 用缩写推
    #   b) 名字里有脂质英文关键词（`phosphatidylcholine (16:0/18:1)`）→ 用词推
    #   c) 都不行就保持 ChEBI 原判
    n_fix = 0
    for rows in out.values():
        for r in rows:
            better = (_class_from_alias(r.get("alias", ""))
                      or _class_from_name(r.get("name", "")))
            if better and r.get("class") != better:
                r["class"] = better
                n_fix += 1

    # ①d 同一物质只留一条（按「显示名」去重）
    # 🚨 这是接入脂质后暴露的真 bug（2026-12-23）
    # -----------------------------------------
    # C42H82NO8P 的候选排出来是这样：
    #   1. 1-hexadecanoyl-2-(9Z-octadecenoyl)-sn-...  alias=PC 34:1  ← LMSD 桥来的
    #   2. phosphatidylcholine 34:1                   alias=PC 34:1  ← ChEBI 编码名转的
    # 两条**显示名都是 `PC 34:1`**，界面上看起来就是重复了一行，
    # 而且白占一个候选槽（本来能显示 `PE 37:1` 这种真正不同的物质）。
    #
    # 归一化（2026-12-23 补）：氧化的 `;O` 后缀不能参与去重判断，
    # 因为 ChEBI 的 `sphingomyelin 34:1` 和 LMSD 的 `SM 34:1;O2`
    # 是**同一物质**，只是 LMSD 把鞘氨醇骨架上的两个氧显式写出来了。
    # 不归一化的话 C39H79N2O6P 会同时出现 `SM 34:1` 和 `SM 34:1;O2`
    # 两条，看起来像两个不同化合物。
    #
    # 处理：同 alias 的只留一条，**保留名字更短的那条**（通常就是
    # ChEBI 的 `phosphatidylcholine 34:1`，比 60 字符的 IUPAC 名可读），
    # 并把两条的 id/kegg 信息合并到留下的那条上。
    n_dup = 0
    for fml, rows in out.items():
        if len(rows) < 2:
            continue
        seen: dict[str, int] = {}
        keep: list[dict] = []
        for r in rows:
            key = _dedup_key(r)
            if not key:
                keep.append(r)
                continue
            if key in seen:
                # 撞了：留名字短的那条，但把 id/kegg 补过去
                old = keep[seen[key]]
                if len(r.get("name", "")) < len(old.get("name", "")):
                    for f in ("id", "kegg", "stars"):
                        if not r.get(f) and old.get(f):
                            r[f] = old[f]
                    keep[seen[key]] = r
                else:
                    for f in ("id", "kegg", "stars"):
                        if not old.get(f) and r.get(f):
                            old[f] = r[f]
                n_dup += 1
                continue
            seen[key] = len(keep)
            keep.append(r)
        out[fml] = keep

    # ② 脂质条目填空位
    n_new, n_full, n_pure = 0, 0, 0
    for fml, items in new_entries.items():
        items = sorted(items, key=_sort_key)
        cur = out.get(fml) or []

        # 去重：同名的不要（缩写可能与 ChEBI 名撞）
        have = {r.get("name", "") for r in cur}
        items = [e for e in items if e["name"] not in have]
        clean = [{k: v for k, v in e.items() if not k.startswith("_")}
                 for e in items]

        room = limit - len(cur)
        if room <= 0:
            n_full += 1
            continue          # ChEBI 已占满，宁缺勿滥
        if not cur:
            n_pure += 1
        taken = clean[:room]
        n_new += len(taken)
        out[fml] = cur + taken

    print(f"   挂别名 {n_alias} 条（LMSD id 桥）+ {n_code} 条"
          f"（ChEBI 编码式名转换）+ {n_code2} 条（链组成求和）")
    print(f"   纠正类别 {n_fix} 条（ChEBI 把脂质判成季铵盐/氨基酸等）")
    print(f"   显示名去重 {n_dup} 条（同一条物质被 ChEBI 和 LMSD 各列一次）")
    print(f"   脂质填空 {n_new} 条"
          f"（纯新增分子式 {n_pure} 个 / ChEBI 已占满跳过 {n_full} 个）")
    return out


if __name__ == "__main__":
    # 单独跑：只做脂质部分，把结果写成一个独立的小库便于检查
    db_path = os.path.join(_ROOT, "data", "compounds.json.gz")
    with gzip.open(db_path, "rt", encoding="utf-8") as fp:
        raw = json.load(fp)
    chebi = raw["compounds"]
    print(f"现有库：{len(chebi)} 个分子式")

    if "--download" in sys.argv:
        download_lmsd(force="--force" in sys.argv)

    ne, al = build_lipid_entries(chebi)
    merged = merge_into(chebi, ne, al)
    print(f"合并后：{len(merged)} 个分子式 / "
          f"{sum(len(v) for v in merged.values())} 条")

    print("\n抽查（脂质组学真实靶标）：")
    for fml in ("C42H82NO8P", "C55H100O6", "C39H79N2O6P",
                "C34H67NO3", "C27H46O", "C16H32O2"):
        rows = merged.get(fml) or []
        print(f"  {fml}")
        for r in rows:
            al_ = f"  (别名 {r['alias']})" if r.get("alias") else ""
            src = " LIPID" if r.get("src") == "LM" else ""
            print(f"     {r['name'][:56]:58s} [{r.get('class','')}]{src}{al_}")
