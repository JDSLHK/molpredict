# -*- coding: utf-8 -*-
"""构建化合物库：ChEBI 官方数据 → data/compounds.json

为什么要从 PubChem+KEGG 换成 ChEBI（2026-12-23 泰哥说「从公开途径能获取多少就多少」）
--------------------------------------------------------------------------------
旧版（build_compound_db.py）的两个硬伤：

  1. **覆盖率由我手写的分子式清单决定。** CORE_FORMULAS 只有 38 个式子，
     清单写完覆盖就封顶了 —— 这跟「能获取多少就要多少」正好相反。
     现在 47033 个分子式，全部由 ChEBI 数据自动枚举。

  2. **类别靠我编规则猜。** compound_class.py 里 `C6H12O6 → 糖`、
     `"glucose" in name → 糖` 是我拍脑袋写的，必然漏必然错
     （Palmitic acid 被判成「有机酸」而不是「脂肪酸」）。
     现在类别来自 ChEBI 官方 is_a 本体，沿树向上找到最具体的粗粒度祖先。

数据来源与许可（软件要公开，这点必须落实）
--------------------------------------
  ChEBI  EMBL-EBI，**CC BY 4.0**（可商用，需署名）
         https://www.ebi.ac.uk/chebi/
         随软件分发时在「关于」里写明来源即可（见 _source / _license）。

  对比旧方案的坑：KEGG 是「学术免费、商用需授权」，软件公开后
  商用用户会踩许可问题，所以这次把它彻底换掉。

  ⚠️ 注意：KEGG 编号仍然用作**排序信号**（见下），但用的是 ChEBI
  自己维护的跨库映射表（database_accession），不是从 KEGG 抓数据。
  落盘的只有「分子式→名称/类别」，不含 KEGG 的原始内容。

排序：为什么必须用 KEGG 编号，不能用 stars
---------------------------------------
实测发现 ChEBI 的 stars 在这个库里几乎是常数（14 万条里绝大多数是 3），
完全无法区分「常见」和「冷门」。按 stars + 名字长度排出来是这样：

    C6H12O6 → idose / allose / gulose / talose / altrose   ← 葡萄糖进不了前 5

原因是 idose 只有 5 个字母，比 glucose 短。这是彻底的错误排序。

改用 KEGG 编号后立刻正常：

    C6H12O6 → D-glucopyranose(C00031) / D-fructose(C00095) / …
    C6H13NO2 → L-leucine(C00123) / L-isoleucine(C00407) / …
    C5H9NO2 → L-proline(C00148) / D-proline(C00763) / …
    C2H5NO2 → glycine(C00037) / …（甘氨酸就是 C00037）

**这不是巧合**：KEGG 建库时按重要性递增编号（C00001 水、C00002 ATP、
C00022 丙酮酸、C00031 葡萄糖、C00037 甘氨酸），编号本身就是
「这个代谢物有多基础」的天然排序。有 KEGG 编号 = 被 KEGG 认定为
真实生物分子，这比任何我编的启发式规则都可靠。

脏数据过滤：为什么必须做
--------------------
ChEBI 里混着 848 条 "…residue"、1003 条 "…group"、还有一条
`Fibrin`（纤维蛋白！分子式 C5H11N3O2）。这些是**分子碎片和伪化合物**，
不是能独立存在于样本里的物质。

实测影响：它们只占 0.68% 的槽位，却污染了 1.7% 的分子式 top1 ——
其中就包括 C5H11N3O2 被 Fibrin 占了第一名。所以必须滤。

运行
----
  python build_compounds_chebi.py --download   # ① 先下载原始数据（约 26 MB）
  python build_compounds_chebi.py              # ② 构建（约 10 秒）
  python build_compounds_chebi.py --stats      # 只看统计，不写文件

⚠️ data/_chebi/ 里的原始文件不进版本库（26 MB，且随时能重新下）。
   仓库里只提交 data/compounds.json.gz（1.65 MB）—— 它是确定性产物，
   别人 clone 下来直接能用，不必为了 4 万个分子式去拉 26 MB。
"""
import sys, os, json, gzip, re, time, collections

# 🚨 别用 `sys.stdout = io.TextIOWrapper(sys.stdout.buffer, ...)`（2026-12-23 踩坑）
# -----------------------------------------------------------------------------
# 那样写等于在同一个 buffer 上再包一层。一旦本模块被 `import`（比如写探针
# 脚本），外层 wrapper 被 GC 时会 close() 掉那个共享 buffer，于是主程序
# 后面所有 print 全部 `ValueError: I/O operation on closed file`。
# 正确做法是只调整**现有**流的编码，不新建包装层。
try:
    sys.stdout.reconfigure(encoding="utf-8")
except Exception:
    pass

_ROOT = os.path.dirname(os.path.abspath(__file__))
SRC = os.path.join(_ROOT, "data", "_chebi")
OUT = os.path.join(_ROOT, "data", "compounds.json")

# ── 分子式过滤 ────────────────────────────────────────────────────
# 只认纯分子式：C / CH4 / C6H12O6 …
# 排除 (C4H6O2)n、含 R 基、含电荷符号等非唯一结构
_FORMULA_OK = re.compile(r"^(?:[A-Z][a-z]?\d*)+$")

# 允许的元素（与 core.py 的原子量表一致；出现别的元素说明库里是金属配合物，
# 我们算不了质量，直接跳过而不是崩掉）
_ELEMENTS = set("C H N O P S F Cl Br I Si B Se Na K Ca Mg Fe Zn Cu Mn".split())

# 单个分子总原子数上限。用来挡掉聚合物和超大脂质 ——
# 200 个原子已经覆盖到 C60 富勒烯级别，超出基本不是 LC-MS 目标物。
_MAX_ATOMS = 200

# ── 名称过滤：剔除分子碎片 / 伪化合物 ─────────────────────────────
# 这些词出现在 ChEBI 名称里时，几乎都是「某个大分子的一部分」而不是独立物质：
#   serine residue        → 蛋白水解后的残基式，不是游离丝氨酸
#   glutamoyl group       → 取代基式，带悬空键
#   N6-lipoyl-L-lysine residue → 蛋白修饰位点
# 它们有正确的分子式，但**不在样本里以游离形式存在**，列出来会误导。
# 注意用 \b 词边界，避免误伤 "nitrogen group" 这类正常描述。
_NAME_BAD = re.compile(
    r"(?i)("
    r"\bresidue\b|\bresidues\b|"
    r"\bgroup\b|\bmoiety\b|\bfragment\b|"
    r"\bmixture\b|\bunknown\b|\bunidentified\b|"
    r"\banalogue?\b|\bderivative\b|"
    r"\bfibrin\b|\bprotein\b|\benzyme\b|\bantibody\b|"
    r"\balbumin\b|\bhemoglobin\b|\bpeptide chain\b|"
    r"\bpolymer\b|\bextract\b"
    r")")

# 名称里的 ChEBI 标记语言（12.9% 的名称带这些，如 `<small>D</small>-glucose`）
_TAG = re.compile(r"</?(?:small|i|em|sub|sup|b|strong|span)[^>]*>")

# 混合物 / 外消旋体 / 未定义立体化学的「伪化合物」条目
# 2026-12-23 发现：`lactic acid`（CHEBI:749277）的 is_a 链是
#     racemate → mixture → chemical substance → chemical entity
# 完全走不到化学分类树，所以类别是空的。这类条目的本质是
# 「D 型和 L 型的混合物」，不是一种物质 —— 质谱上确实分不开，
# 但把它当候选列出来会让人误以为存在「外消旋乳酸」这个东西。
# 正确的做法是列 (S)-lactic acid / (R)-lactic acid。
_RACEMIC = re.compile(
    r"(?i)^\(?\s*(?:dl|d/l|rac|racemic|dl-)\s*\)?[\s\-–]?"
    r"|\b(?:racemate|racemic mixture|dl-mixture)\b")


def _looks_systematic(name: str) -> int:
    """名字像不像 IUPAC 系统名？1 = 像，0 = 像俗名。用于排序时把俗名提前。

    🚨 为什么需要这个（2026-12-23 实测）
    ---------------------------------
    尿酸的候选排出来是：
        1. 7,9-dihydro-1H-purine-2,6,8(3H)-trione   ← IUPAC 名
        2. uric acid                                ← 人认得的名字
    两个候选指向同一物质，但按「名字越长越靠后」的规则，IUPAC 名反而
    被排到了前面 —— 在质谱软件里这毫无用处，没人会看着
    `7,9-dihydro-1H-purine-2,6,8(3H)-trione` 认出那是尿酸。

    判据取得很保守，只认**明确的系统名特征**：
      · 大量逗号分隔的位标数字（7,9-dihydro-…）
      · 括号里带 H 的氢化标记（1H-purine、2,6,8(3H)）
      · 连续多层位标（2,6,8(3H)）
    不认「长度」——`dimethylglycine` 长但是俗名。
    """
    if not name:
        return 0
    score = 0
    # 位标数字：`2,6,8` / `7,9-` 这类，正常俗名极少出现
    if len(re.findall(r"\d+(?:,\d+){2,}", name)) >= 1:
        score += 2
    # 环系氢化标记：1H-purine / 9H- / (3H)
    if re.search(r"\b\d+[HR]S?-", name) or re.search(r"\(\d+H\)", name):
        score += 1
    # 嵌套方括号（环系命名）
    if re.search(r"\[[^\]]*\]", name):
        score += 1
    # 一串位标+字母混排，且没有空格分隔的俗名部分
    if len(re.findall(r"\d+[a-z]?[,)]", name)) >= 3:
        score += 1
    return 1 if score >= 2 else 0


# ── 第一步：chemical_data.tsv.gz → chebi_id: (formula, mono_mass, charge) ──
def read_chemical_data():
    """返回 chebi_id -> dict(formula, mass, charge)

    🚨 一个 chebi_id 可能有多行（不同 charge 的同一分子，比如胆碱
    中性式和阳离子式各一行）。质谱用的必须是**质量对得上离子的那一行**，
    所以这里优先保留 |charge| 最小的 —— 也就是中性式。
    离子形态由 solve.py 的加合物模型负责，库层只存中性。
    """
    path = os.path.join(SRC, "chemical_data.tsv.gz")
    out = {}
    n_all = n_poly = n_bad_el = n_big = 0
    with gzip.open(path, "rt", encoding="utf-8", errors="replace") as fp:
        hdr = fp.readline().rstrip("\n").split("\t")
        ix = {k: i for i, k in enumerate(hdr)}
        need = ("compound_id", "formula", "charge", "monoisotopic_mass")
        if any(k not in ix for k in need):
            raise SystemExit(f"chemical_data.tsv 缺列：{hdr}")
        for line in fp:
            p = line.rstrip("\n").split("\t")
            if len(p) < len(hdr):
                continue
            n_all += 1
            formula = p[ix["formula"]].strip()
            if not formula or not _FORMULA_OK.match(formula):
                n_poly += 1
                continue

            els = re.findall(r"([A-Z][a-z]?)(\d*)", formula)
            if any(e not in _ELEMENTS for e, _ in els):
                n_bad_el += 1
                continue
            total = sum(int(c) if c else 1 for _, c in els)
            if total > _MAX_ATOMS:
                n_big += 1
                continue

            try:
                mass = float(p[ix["monoisotopic_mass"]] or 0)
                charge = int(p[ix["charge"]] or 0)
            except ValueError:
                continue
            if mass <= 0:
                continue

            cid = "CHEBI:" + p[ix["compound_id"]]
            prev = out.get(cid)
            # 中性式优先；同电荷下取质量更小的（避免取到加合形态）
            if prev is None or (abs(charge), mass) < (abs(prev["charge"]), prev["mass"]):
                out[cid] = {"formula": formula, "mass": mass, "charge": charge}

    print(f"   chemical_data: {n_all} 行 → 可用 {len(out)}")
    print(f"     剔除：非纯式 {n_poly} / 含不支持元素 {n_bad_el} / 原子过多 {n_big}")
    return out


# ── 第二步：compounds.tsv.gz → 名称、星级、来源 ─────────────────
def read_compounds():
    path = os.path.join(SRC, "compounds.tsv.gz")
    out = {}
    with gzip.open(path, "rt", encoding="utf-8", errors="replace") as fp:
        hdr = fp.readline().rstrip("\n").split("\t")
        ix = {k: i for i, k in enumerate(hdr)}
        for line in fp:
            p = line.rstrip("\n").split("\t")
            if len(p) < len(hdr):
                continue
            acc = p[ix["chebi_accession"]].strip()
            name = p[ix["name"]].strip()
            if not acc or not name:
                continue
            try:
                stars = int(p[ix["stars"]] or 2)
            except ValueError:
                stars = 2
            out[acc] = {
                "name": _TAG.sub("", name).strip(),
                "stars": stars,
                "source": p[ix["source"]].strip(),
            }
    print(f"   compounds: {len(out)} 条名称")
    return out


# ── 第三步：跨库映射 → KEGG 编号（排序主键） ──────────────────────
def read_kegg_order():
    """chebi_id -> KEGG 编号（如 C00123 → 123）。

    为什么要它：stars 近乎常数，无法排序。KEGG 编号是天然的
    「基础程度」序（见文件头说明）。
    """
    src_name = {}
    p2 = os.path.join(SRC, "source.tsv.gz")
    if os.path.exists(p2):
        with gzip.open(p2, "rt", encoding="utf-8", errors="replace") as fp:
            fp.readline()
            for line in fp:
                p = line.rstrip("\n").split("\t")
                if len(p) >= 2:
                    src_name[p[0]] = p[1]
    # 🚨 source 名是 "KEGG COMPOUND" 不是 "KEGG"，用 == 会 0 命中（踩过）
    kegg_sid = {k for k, v in src_name.items() if "KEGG" in v.upper()}

    path = os.path.join(SRC, "database_accession.tsv.gz")
    out = {}
    if not os.path.exists(path):
        print("   database_accession.tsv.gz 不存在 —— 排序退化为按 stars")
        return out
    with gzip.open(path, "rt", encoding="utf-8", errors="replace") as fp:
        fp.readline()
        for line in fp:
            p = line.rstrip("\n").split("\t")
            if len(p) < 6 or p[5] not in kegg_sid:
                continue
            m = re.fullmatch(r"C(\d+)", p[2].strip())
            if not m:
                continue
            cid = "CHEBI:" + p[1]
            num = int(m.group(1))
            if cid not in out or num < out[cid]:
                out[cid] = num
    print(f"   KEGG 映射: {len(out)} 个化合物有编号")
    return out


# ── 第四步：本体 is_a 树 → 类别 ───────────────────────────────────
# 这是「类别」的唯一来源。手写规则表（compound_class.py）已被取代。
#
# ⚠️ 英文类名必须和 ChEBI 本体里的 `name:` 完全一致（小写比较）。
#    2026-12-23 实测：写了 126 个候选名，104 个命中、22 个在本体里根本
#    没有这个名字（例如 `betaine`、`vitamin`、`antibiotic`），纯浪费。
#    下面标注了**已核实存在**的类名，新增时务必先跑 _probe_class.py 查证。
BROAD_CLASSES = {
    # 中文类别名 -> ChEBI 本体里的英文类名（小写精确匹配）
    "氨基酸": ("amino acid", "alpha-amino acid", "amino-acid derivative",
              "amino acid derivative", "proteinogenic amino acid",
              # 各类氨基酸骨架（ChEBI 用这些做直接父类）
              "glycine derivative", "alanine derivative", "serine derivative",
              "leucine derivative", "isoleucine derivative",
              "valine derivative", "proline derivative", "lysine derivative",
              "arginine derivative", "histidine derivative",
              "aspartic acid derivative", "glutamic acid derivative",
              "threonine derivative", "methionine derivative",
              "tryptophan derivative", "tyrosine derivative",
              "phenylalanine derivative", "cysteine derivative",
              "asparagine derivative", "glutamine derivative",
              "amino dicarboxylic acid", "diamino acid",
              "aromatic amino acid", "branched-chain amino acid"),
    "肽": ("peptide", "dipeptide", "tripeptide", "oligopeptide",
           "peptide zwitterion", "peptide anion", "peptide cation",
           "polypeptide"),
    "脂肪酸": ("fatty acid", "saturated fatty acid", "unsaturated fatty acid",
              "long-chain fatty acid", "fatty acid anion", "fatty acid derivative",
              "monounsaturated fatty acid", "polyunsaturated fatty acid",
              "short-chain fatty acid", "medium-chain fatty acid",
              "very long-chain fatty acid", "hydroxy fatty acid",
              "2-hydroxy fatty acid", "omega-hydroxy fatty acid",
              "branched-chain fatty acid", "conjugated fatty acid"),
    "有机酸": ("carboxylic acid", "monocarboxylic acid", "dicarboxylic acid",
              "tricarboxylic acid", "hydroxy acid", "carboxylic acid anion",
              "keto acid", "hydroxy carboxylic acid", "aldonic acid",
              "uronic acid", "sugar acid", "alpha-hydroxy acid",
              "tricarboxylic acid cycle intermediate", "organic acid"),
    "糖": ("carbohydrate", "monosaccharide", "disaccharide", "oligosaccharide",
           "hexose", "pentose", "amino sugar", "aldose", "ketose",
           "monosaccharide derivative", "tetrose", "heptose",
           "amino monosaccharide", "hexose phosphate", "pentose phosphate",
           "deoxy sugar", "sugar alcohol", "alditol", "glucosamine",
           "galactosamine", "fructose", "glucose", "ribose", "xylose",
           "mannose", "galactose", "sorbose", "raffinose", "trehalose",
           "maltose", "lactose", "sucrose"),
    "核苷酸": ("nucleotide", "ribonucleotide", "deoxyribonucleotide",
              "purine nucleotide", "pyrimidine nucleotide",
              "nucleoside phosphate", "nucleoside triphosphate",
              "nucleoside diphosphate", "nucleoside monophosphate",
              "purine ribonucleotide", "pyrimidine ribonucleotide",
              "adenine nucleotide", "guanine nucleotide",
              "cytosine nucleotide", "uracil nucleotide",
              "cyclic nucleotide", "nucleotide sugar"),
    "核苷": ("nucleoside", "purine nucleoside", "pyrimidine nucleoside",
             "ribonucleoside", "deoxyribonucleoside",
             "adenosine", "guanosine", "cytidine", "uridine", "inosine",
             "thymidine", "xanthosine"),
    "核苷碱基": ("nucleobase", "pyrimidine nucleobase", "purine nucleobase",
                "adenine", "guanine", "cytosine", "uracil", "thymine",
                "hypoxanthine", "xanthine", "purine", "pyrimidine"),
    "胺/多胺": ("amine", "polyamine", "primary amine", "secondary amine",
               "biogenic amine", "amino alcohol", "aminoacetaldehyde",
               "primary aliphatic amine", "secondary aliphatic amine",
               "tertiary amine", "aralkylamine", "phenethylamine",
               "catecholamine", "tyramine", "tryptamine", "putrescine",
               "spermidine", "spermine", "cadaverine", "agmatine"),
    "季铵盐": ("quaternary ammonium ion", "quaternary ammonium salt",
              "choline", "carnitine", "ammonium betaine", "betaine",
              "tetraalkylammonium", "phosphatidylcholine"),
    "脂质": ("lipid", "glycerolipid", "glycerophospholipid", "sphingolipid",
             "steroid", "sterol", "triacylglycerol", "diacylglycerol",
             "ceramide", "bile acid", "glycerophosphocholine",
             "phosphatidic acid", "phosphatidylethanolamine",
             "phosphatidylserine", "phosphatidylinositol",
             "sphingomyelin", "fatty acyl-CoA", "acyl-CoA",
             "steroid sulfate", "steroid glucuronide", "cholesterol",
             "glyceride", "neutral lipid", "membrane lipid"),
    "维生素/辅因子": ("vitamin", "cofactor", "coenzyme", "coenzyme A",
                  "vitamin B", "vitamin E", "vitamin D", "vitamin A",
                  "vitamin B1", "vitamin B2", "vitamin B6", "vitamin B12",
                  "nicotinamide", "riboflavin", "thiamine", "biotin",
                  "folate", "pantothenate", "ascorbate", "tocopherol",
                  "menaquinone", "ubiquinone", "s-adenosylmethionine"),
    "激素": ("hormone", "steroid hormone", "catecholamine", "eicosanoid",
             "prostaglandin", "thyroid hormone", "estrogen", "androgen",
             "progestogen", "glucocorticoid", "mineralocorticoid",
             "insulin", "melatonin", "auxin", "gibberellin", "cytokinin",
             "jasmonic acid", "salicylic acid", "abscisic acid"),
    "生物碱": ("alkaloid", "indole alkaloid", "isoquinoline alkaloid",
               "tropane alkaloid", "purine alkaloid", "aporphine alkaloid",
               "benzylisoquinoline alkaloid", "monoterpene alkaloid",
               "quinolizidine alkaloid", "pyrrolizidine alkaloid",
               "steroidal alkaloid", "ergot alkaloid",
               "caffeine", "nicotine", "morphine", "berberine"),
    "萜类": ("terpenoid", "monoterpenoid", "sesquiterpenoid", "diterpenoid",
             "triterpenoid", "carotenoid", "iridoid", "hemiterpenoid",
             "norterpenoid", "tetraterpenoid", "xanthophyll",
             "retinoid", "limonene", "menthol", "camphor"),
    "酚/苯丙素": ("phenol", "polyphenol", "flavonoid", "phenylpropanoid",
                  "cinnamic acid", "coumarin", "tannin", "hydroxycinnamic acid",
                  "flavone", "flavonol", "flavanone", "isoflavone",
                  "anthocyanidin", "anthocyanin", "chalcone",
                  "hydroxybenzoic acid", "benzenoid", "styrene",
                  "phenylpropanoid", "lignan", "resveratrol", "quercetin"),
    "糖苷": ("glycoside", "glycosyl compound", "saponin", "flavonoid glycoside",
             "O-glycosyl compound", "N-glycosyl compound",
             "S-glycosyl compound", "C-glycosyl compound",
             "glucoside", "galactoside", "rhamnoside", "glucuronide",
             "glycosylamine", "nucleoside"),
    # 寡糖 / 多糖衍生物（2026-12-23 补：acarbose、麦芽糖乙酸酯都漏了）
    "寡糖/多糖": ("oligosaccharide", "oligosaccharide derivative",
                "trisaccharide", "tetrasaccharide", "tetrasaccharide derivative",
                "trisaccharide derivative", "glycan", "carbohydrate derivative",
                "polysaccharide", "maltooligosaccharide", "cyclodextrin"),
    "药物": ("drug", "pharmaceutical", "antibiotic", "antineoplastic agent",
             "antineoplastic", "antimicrobial agent", "anti-inflammatory drug",
             "analgesic", "antiviral drug", "antifungal agent"),
    "毒素": ("mycotoxin", "toxin", "phytotoxin", "bacterial toxin",
             "cyanotoxin", "marine toxin", "aflatoxin"),
    "信号分子": ("signalling molecule", "second messenger", "pheromone",
                "quorum sensing molecule", "nitric oxide"),
}
_CLASS_LOOKUP = {}
for _cn, _ens in BROAD_CLASSES.items():
    for _en in _ens:
        _CLASS_LOOKUP[_en.lower()] = _cn


# ── 第二层：化学结构类别（生化类别归不了时兜底） ──────────────────
# 🚨 为什么需要第二层（2026-12-23）
# -----------------------------
# 第一版只有生化类别（氨基酸/糖/脂质/…），结果 53% 的 top1 没有类别。
# 查了几个典型失败案例，它们的 is_a 链上**一个生化类别都没有**：
#
#   2-phenylethanol     → primary alcohol → alcohol → organic hydroxy compound
#   fluorene            → ortho-fused polycyclic arene → polycyclic arene → arene
#   O-phosphoethanolamine → phosphoethanolamine → organic phosphate
#   1,4-dithiane        → dithiane → saturated organic heteromonocyclic parent
#   uric acid           → oxopurine → purines → imidazopyrimidine
#
# 这些不是「生化分类失败」，而是**它们本来就不是生化物质** ——
# 是溶剂、环境污染物、合成中间体。给它们一个化学结构类别
# （「醇」「芳香烃」「有机磷酸」「含硫杂环」「含氮杂环」）比留空有用得多。
#
# 优先级：生化类别永远优先（走 _CLASS_LOOKUP），归不了才用这张表。
# 两层都是 BFS「最浅命中」，但**生化整体优于结构**，因为
# 「氨基酸」比「有机酸」有信息量。
CHEM_CLASSES = {
    "醇": ("alcohol", "primary alcohol", "secondary alcohol", "tertiary alcohol",
           "polyol", "diol", "triol", "aliphatic alcohol", "aryl alcohol",
           "amino alcohol", "hydroxy compound"),
    "醛": ("aldehyde", "aliphatic aldehyde", "aromatic aldehyde",
           "hydroxyaldehyde", "dialdehyde"),
    "酮": ("ketone", "aliphatic ketone", "aromatic ketone", "diketone",
           "cyclic ketone", "hydroxyketone", "enone"),
    "酯": ("ester", "carboxylic ester", "lactone", "lactones",
           "fatty acid ester", "acetate ester"),
    "醚": ("ether", "dialkyl ether", "cyclic ether", "polyether",
           "crown ether", "aryl ether"),
    "酰胺": ("carboxamide", "amide", "fatty amide", "primary amide",
             "secondary amide", "lactam"),
    "腈": ("nitrile", "organonitrile", "cyanide"),
    "芳香烃": ("arene", "polycyclic arene", "benzenes", "alkylbenzene",
               "naphthalene", "anthracene", "phenanthrene", "pyrene",
               "aromatic hydrocarbon", "ortho-fused polycyclic arene"),
    "脂肪烃": ("alkane", "alkene", "alkyne", "aliphatic hydrocarbon",
               "acyclic hydrocarbon", "saturated hydrocarbon",
               "unsaturated hydrocarbon", "terpene"),
    "脂环烃": ("cyclic hydrocarbon", "cycloalkane", "cycloalkene",
               "tricyclic hydrocarbon", "bicyclic hydrocarbon"),
    "卤代物": ("organohalogen compound", "organochlorine compound",
               "organobromine compound", "organofluorine compound",
               "organoiodine compound", "haloalkane", "aryl halide"),
    "有机磷酸": ("organic phosphate", "phosphoric ester", "organophosphate",
                 "phosphate ester", "phosphonate", "organophosphorus compound",
                 "phosphoethanolamine", "phosphocholine"),
    "有机硫": ("organosulfur compound", "thiol", "thioether", "sulfide",
               "disulfide", "sulfoxide", "sulfone", "sulfonic acid",
               "thioester", "thiocarboxylic acid"),
    "含氮杂环": ("organonitrogen heterocyclic compound", "pyridine",
                 "pyrrole", "indole", "imidazole", "pyrazine", "pyrimidine",
                 "purines", "quinoline", "isoquinoline", "piperidine",
                 "pyrrolidine", "triazole", "tetrazole", "oxopurine",
                 "imidazopyrimidine", "methylxanthine"),
    "含氧杂环": ("organooxygen heterocyclic compound", "furan", "pyran",
                 "dioxane", "tetrahydrofuran", "epoxide", "oxirane",
                 "benzofuran", "coumarin"),
    "含硫杂环": ("organosulfur heterocyclic compound", "thiophene",
                 "dithiane", "dithiolane", "thiazole", "benzothiazole",
                 "thiopyran"),
    "杂环": ("organic heterocyclic compound", "heterocyclic compound",
             "organic heteromonocyclic compound",
             "organic heterobicyclic compound",
             "organic heteropolycyclic compound", "heteroarene",
             "heterobicyclic compound"),
    # ── 下面这批是 2026-12-23 看「有 KEGG 编号却没类别」的 675 条时补的 ──
    # 典型漏网：tramadol(曲马多)、amitraz(双甲脒)、alendronic acid(阿仑膦酸)、
    #           2-nitrofluorene、N-methyl-4-phenylpyridinium、acetohydrazide
    "硝基化合物": ("nitroarene", "nitrohydrocarbon", "C-nitro compound",
                 "nitro compound", "nitroalkane"),
    "肼/酰肼": ("hydrazide", "carbohydrazide", "hydrazine", "hydrazone",
               "carbohydrazide", "semicarbazide", "thiosemicarbazide"),
    "脒/胍": ("amidine", "carboxamidine", "guanidine", "guanidines",
             "formamidine", "formamidines", "biguanide"),
    "有机膦/膦酸": ("phosphonic acid", "phosphonic acids", "bisphosphonate",
                 "1,1-bis(phosphonic acid)", "phosphonate",
                 "organophosphonic acid"),
    "有机阳离子/离子": ("organic cation", "pyridinium ion", "quaternary ammonium ion",
                   "organic ion", "cation", "iminium ion", "oxonium ion",
                   "sulfonium ion"),
    "偶氮/重氮": ("azo compound", "diazonium", "diazo compound",
                "azobenzene", "hydrazone"),
    "腙/肟": ("hydrazone", "oxime", "nitroso compound", "nitrone"),
    "多环芳烃": ("acenes", "anthracenes", "naphthalene", "phenanthrenes",
               "pyrenes", "chrysenes", "fluorenes", "carbopolycyclic compound",
               "carbotricyclic compound", "carbotetracyclic compound"),
    "烯炔": ("enyne", "polyene", "olefin", "acetylenic compound",
             "olefinic compound", "alkadiene", "alkatriene"),
    "糖醛酸/糖酸": ("aldonic acid", "uronic acid", "sugar acid",
                    "glucuronic acid", "galacturonic acid", "gluconic acid"),
    "无机/简单分子": ("inorganic molecular entity", "inorganic ion",
                      "monoatomic ion", "elemental molecular entity",
                      "water", "hydride", "carbon oxide"),
    # ── 兜底类别（2026-12-23） ──────────────────────────────────────
    # ChEBI 里有一类条目（tramadol 曲马多、haloxyfop 吡氟禾草灵…）的
    # is_a 链是：
    #     racemate → mixture → chemical substance → chemical entity
    # 完全绕开了化学分类树，所以前面所有类别都匹配不到。
    # 这类条目的本质是「D/L 两种对映体的混合物」，给它标「外消旋体」
    # 比留空诚实 —— 质谱上它确实是一个峰，但化学上它不是一个纯物质。
    "外消旋体/混合物": ("racemate", "mixture", "chemical substance",
                    "enantiomer mixture", "stereoisomer mixture"),
}
_CHEM_LOOKUP = {}
for _cn, _ens in CHEM_CLASSES.items():
    for _en in _ens:
        _CHEM_LOOKUP[_en.lower()] = _cn

# 结构类别的「具体度」权重：同一化合物命中多个结构类别时，取更具体的。
# 🚨 为什么需要这个（2026-12-23）
# ---------------------------
# 一个化合物往往同时 is_a 好几层结构类别，例如咖啡因：
#     caffeine → purine alkaloid → alkaloid → organonitrogen compound
#              → imidazopyrimidine → organic heterobicyclic compound
# 如果只按「BFS 层数最小」取，会在同一层拿到多个候选（含氮杂环 vs 杂环），
# 结果是「杂环」占了 4867 个分子式 —— 但这个标签几乎没信息量。
#
# 所以给每个类别一个具体度分数，同层命中时取分数高的。
# 分数纯按「信息量」主观排序，但比留一个「杂环」强得多。
_CLASS_SPECIFIC = {
    "氨基酸": 100, "肽": 95, "脂肪酸": 90, "核苷酸": 90, "核苷": 88,
    "核苷碱基": 88, "糖": 88, "寡糖/多糖": 85, "糖苷": 80,
    "脂质": 85, "季铵盐": 85, "维生素/辅因子": 85, "激素": 85,
    "生物碱": 82, "萜类": 80, "酚/苯丙素": 80, "毒素": 80, "信号分子": 80,
    "药物": 78, "有机酸": 70, "胺/多胺": 70, "糖醛酸/糖酸": 75,
    "含氮杂环": 60, "含硫杂环": 60, "含氧杂环": 60,
    "有机膦/膦酸": 60, "有机磷酸": 58, "有机硫": 55, "硝基化合物": 55,
    "肼/酰肼": 55, "脒/胍": 55, "腙/肟": 55, "偶氮/重氮": 55,
    "有机阳离子/离子": 50, "多环芳烃": 50, "烯炔": 45,
    "酰胺": 45, "酯": 40, "醚": 40, "酮": 40, "醛": 40, "醇": 40,
    "腈": 40, "芳香烃": 40, "卤代物": 40, "脂肪烃": 35, "脂环烃": 35,
    "杂环": 20, "外消旋体/混合物": 15, "无机/简单分子": 10,
}


def read_ontology():
    """chebi_lite.obo → (id -> is_a 列表, id -> 名称)

    lite 版只含名称和 is_a，正够用；full 版有 100+ MB 的化学属性，
    这里不需要。
    """
    path = os.path.join(SRC, "chebi_lite.obo.gz")
    if not os.path.exists(path):
        print("   ⚠ chebi_lite.obo.gz 不存在 —— 类别将为空")
        return {}, {}

    parents = collections.defaultdict(list)
    names = {}
    cur = None
    for line in gzip.open(path, "rt", encoding="utf-8", errors="replace"):
        line = line.rstrip("\n")
        if line.startswith("id: CHEBI:"):
            cur = line[4:].strip()
        elif line.startswith("name: ") and cur:
            names.setdefault(cur, line[6:].strip())
        elif line.startswith("is_a: CHEBI:") and cur:
            parents[cur].append(line[6:].split("!")[0].strip())
        elif line == "":
            cur = None
    print(f"   ontology: {len(names)} 个类，"
          f"{sum(len(v) for v in parents.values())} 条 is_a 边")
    return parents, names


def assign_classes(ids, parents, onames):
    """给每个化合物找**最具体**的粗粒度类别 → {chebi_id: 中文类别}

    两层分类，生化类别优先：
      ① BROAD_CLASSES（生化类别：氨基酸/糖/脂质/…）
      ② CHEM_CLASSES（结构类别：醇/芳香烃/含氮杂环/…），只在①找不到时用

    🚨 取「最浅命中」不是「最深命中」（2026-12-23 修了一个方向性错误）
    ----------------------------------------------------------------
    直觉上「最具体 = 离叶子最远 = 层次最深」，但这里**正好相反**。

    看甘氨酸的 is_a 链（BFS 从叶子往上走）：

        glycine
          └ d=1  serine family amino acid
              └ d=2  alpha-amino acid
                  └ d=3  amino acid        ← 这个才该选
                      └ d=4  carboxylic acid  ← 深度更大，但更笼统

    `amino acid` 比 `carboxylic acid` 具体，深度却更**小**。
    因为沿 is_a 向上是从特殊到一般，深度就是「笼统程度」。

    实测对比（35 个已知代谢物）：
        取最深（旧） → 正确 14/35（甘氨酸、亮氨酸全被判成「有机酸」，
                                棕榈酸判成「有机酸」而不是「脂肪酸」）
        取最浅（新） → 正确 33/35

    所以取 BFS 层数**最小**的那个命中。
    """
    bio_anchor = {cid: _CLASS_LOOKUP[nm.lower()]
                  for cid, nm in onames.items()
                  if nm.lower() in _CLASS_LOOKUP}
    chem_anchor = {cid: _CHEM_LOOKUP[nm.lower()]
                   for cid, nm in onames.items()
                   if nm.lower() in _CHEM_LOOKUP}
    print(f"   锚点：生化类别 {len(bio_anchor)} 个 / 结构类别 {len(chem_anchor)} 个")

    out = {}
    n_bio = n_chem = n_none = 0
    for i, cid in enumerate(ids):
        best_bio, best_bio_k = None, None      # k = (深度, -具体度)
        best_chem, best_chem_k = None, None
        frontier, seen = [(cid, 0)], {cid}
        while frontier:
            nxt = []
            for node, d in frontier:
                if d > 8:
                    continue
                # 排序键：(BFS 深度, -具体度)
                # 深度更小 = 更靠近叶子 = 更具体；同深度时具体度高的优先
                if node in bio_anchor:
                    k = (d, -_CLASS_SPECIFIC.get(bio_anchor[node], 50))
                    if best_bio_k is None or k < best_bio_k:
                        best_bio, best_bio_k = bio_anchor[node], k
                if node in chem_anchor:
                    k = (d, -_CLASS_SPECIFIC.get(chem_anchor[node], 30))
                    if best_chem_k is None or k < best_chem_k:
                        best_chem, best_chem_k = chem_anchor[node], k
                for p in parents.get(node, ()):
                    if p not in seen:
                        seen.add(p)
                        nxt.append((p, d + 1))
            frontier = nxt

        # 生化优先 —— 「氨基酸」比「有机酸」有信息量；
        # 但当结构类别明显更具体（快照深度小很多）时也不能硬压。
        # 判据：结构类别的深度如果不是更深，就用它（说明它跟生化类别
        # 在同一层甚至更靠叶子，信息量不输）。
        if best_bio is not None and best_chem is not None:
            if best_chem_k[0] < best_bio_k[0]:
                out[cid] = best_chem
                n_chem += 1
            else:
                out[cid] = best_bio
                n_bio += 1
        elif best_bio is not None:
            out[cid] = best_bio
            n_bio += 1
        elif best_chem is not None:
            out[cid] = best_chem
            n_chem += 1
        else:
            n_none += 1
        if (i + 1) % 50000 == 0:
            print(f"      …{i + 1}/{len(ids)}", flush=True)
    print(f"   生化类别 {n_bio} / 结构类别 {n_chem} / 无类别 {n_none}")
    return out


# ── 主流程 ────────────────────────────────────────────────────────
# 需要下载的原始文件（相对 data/_chebi/）
# EBI 的 ftp 服务器会中途断连（IncompleteRead），所以必须走
# fetch_resume.py 的分块续传，不能一次 read() 到底。
_FILES = [
    ("https://ftp.ebi.ac.uk/pub/databases/chebi/flat_files/"
     "chemical_data.tsv.gz", "chemical_data.tsv.gz"),
    ("https://ftp.ebi.ac.uk/pub/databases/chebi/flat_files/"
     "compounds.tsv.gz", "compounds.tsv.gz"),
    ("https://ftp.ebi.ac.uk/pub/databases/chebi/flat_files/"
     "database_accession.tsv.gz", "database_accession.tsv.gz"),
    ("https://ftp.ebi.ac.uk/pub/databases/chebi/flat_files/"
     "source.tsv.gz", "source.tsv.gz"),
    ("https://ftp.ebi.ac.uk/pub/databases/chebi/ontology/"
     "chebi_lite.obo.gz", "chebi_lite.obo.gz"),
]


def download_all():
    """下载全部原始文件（已存在且非空则跳过）。"""
    from fetch_resume import fetch
    os.makedirs(SRC, exist_ok=True)
    for url, fn in _FILES:
        dst = os.path.join(SRC, fn)
        if os.path.exists(dst) and os.path.getsize(dst) > 10000:
            print(f"   跳过 {fn}（已存在 {os.path.getsize(dst)/1e6:.2f} MB）")
            continue
        print(f"   下载 {fn} …")
        n = fetch(url, dst)
        print(f"   完成 {fn}  {n/1e6:.2f} MB")

    # 脂质（LIPID MAPS LMSD）。它是可选增强，下载失败不该让整个流程中断 ——
    # 没有它也能出一个「只有 ChEBI」的库，只是脂类会弱一些。
    try:
        import build_lipids
        build_lipids.download_lmsd()
    except Exception as e:
        print(f"   ⚠️ LMSD 下载失败（脂质将缺失）：{type(e).__name__}: {e}")


def main():
    stats_only = "--stats" in sys.argv
    t0 = time.time()

    if "--download" in sys.argv:
        print("⓪ 下载 ChEBI 原始数据（约 26 MB，断点续传）…")
        download_all()
        print()

    print("① 读 ChEBI 原始文件 …")
    chem = read_chemical_data()
    comp = read_compounds()
    kegg = read_kegg_order()

    print()
    print("② 合并 + 过滤 …")
    rows, n_dirty = [], 0
    for cid, c in chem.items():
        m = comp.get(cid)
        if not m:
            continue              # chemical_data 有、compounds 没有 → 不是化合物条目
        name = m["name"]
        if not name or len(name) > 80:
            continue
        if _NAME_BAD.search(name):    # 分子碎片 / 伪化合物
            n_dirty += 1
            continue
        rows.append({
            "id": cid, "formula": c["formula"], "mass": c["mass"],
            "name": name, "stars": m["stars"], "kegg": kegg.get(cid),
        })
    print(f"   保留 {len(rows)} 条（滤掉碎片/伪化合物 {n_dirty} 条）")

    by_formula = collections.defaultdict(list)
    for r in rows:
        by_formula[r["formula"]].append(r)
    n_kegg_f = len({r["formula"] for r in rows if r["kegg"] is not None})
    print(f"   覆盖 {len(by_formula)} 个分子式，"
          f"其中 {n_kegg_f} 个含至少一个 KEGG 已收录物质")

    print()
    print("③ 读本体，给每个化合物定类别 …")
    parents, onames = read_ontology()
    cls_map = assign_classes([r["id"] for r in rows], parents, onames)
    print(f"   有类别的条目：{len(cls_map)}/{len(rows)}"
          f"（{len(cls_map) / max(len(rows), 1) * 100:.0f}%），"
          f"共 {len(set(cls_map.values()))} 类")

    if stats_only:
        print()
        print("   类别分布：")
        for k, v in collections.Counter(cls_map.values()).most_common():
            print(f"      {v:6d}  {k}")
        print(f"\n耗时 {time.time() - t0:.1f}s（--stats 模式，未写文件）")
        return

    print()
    print("④ 每式取 top5 并写出 …")
    # ── 排序规则（这是「最可能」的全部含义，必须写清楚） ──────────────
    # ① 「像俗名」优先（_looks_systematic==0）。
    # ② 有 KEGG 编号的优先：等于「KEGG 认定这是真实生物分子」。
    #    这是唯一的外部生物学证据，比我编的任何规则都可靠。
    # ③ KEGG 编号升序：编号小 = 更基础的代谢物（C00037 甘氨酸在前）。
    # ④ stars 降序：同为 KEGG 收录时，EBI 校对过的优先。
    # ⑤ 名字长度升序、字典序：保证同输入同输出（可复现）。
    #
    # 🚨 ① 必须排在 ② 前面（2026-12-23 踩坑）
    # -------------------------------------
    # 尿酸排出来是：
    #     1. 7,9-dihydro-1H-purine-2,6,8(3H)-trione  ← 有 C00366
    #     2. uric acid                              ← 没有 KEGG 编号
    # 因为 ChEBI 把 KEGG 的 C00366 只映射到了那一条系统名条目上，
    # 而 `uric acid` 这条是 EBI 自己另建的、没挂 KEGG 号。
    # 结果「有编号优先」把 IUPAC 名顶到了第一，俗名被压在下面。
    # 在质谱软件里这是灾难 —— 没人能看着
    # `7,9-dihydro-1H-purine-2,6,8(3H)-trione` 认出那是尿酸。
    # 所以先判「像不像俗名」，再判有没有编号。
    #
    # ⚠️ 这里**不**做「像不像代谢物」的启发式判断 —— 那是 MS2 打分的
    #    工作，库层只负责按可信度列候选，两件事混一起会互相污染。
    #
    # ── 同一 KEGG 编号只留一个（2026-12-23 修） ─────────────────────
    # 实测问题：C6H12O6 排出来是
    #     D-glucopyranose(C00031) / D-fructose(C00095) / D-fructofuranose(C00095)
    # 后两个**是同一个物质**（KEGG 把呋喃型/开链型算同一个 C 编号），
    # 白白占掉一个候选槽，把 D-galactose 挤到第 4。
    # C5H10O5 的 D-xylopyranose / aldehydo-D-xylose（都是 C00181）、
    # C11H12N2O2 的 L-tryptophan(C00078) / tryptophan(C00806) 同理。
    #
    # 去重只针对「有 KEGG 编号」的：没有编号的无法判断是否同一物质，
    # 宁可留着（比如各种立体异构体，它们质量相同但确实是不同化合物）。
    db = {}
    n_dedup = 0
    for f, items in by_formula.items():
        items.sort(key=lambda r: (_looks_systematic(r["name"]),
                                  r["kegg"] is None, r["kegg"] or 0,
                                  -r["stars"], len(r["name"]), r["name"]))
        picked, seen_kegg = [], set()
        for r in items:
            k = r["kegg"]
            if k is not None:
                if k in seen_kegg:
                    n_dedup += 1
                    continue
                seen_kegg.add(k)
            picked.append(r)
            if len(picked) >= 5:
                break
        db[f] = [{
            "name": r["name"],
            "class": cls_map.get(r["id"], ""),
            "stars": r["stars"],
            "kegg": f"C{r['kegg']:05d}" if r["kegg"] is not None else "",
            "id": r["id"].replace("CHEBI:", ""),
        } for r in picked]
        # ⚠️ 不存 mass（2026-12-23）：分子式 → 精确质量本来就是 core.py 的
        # 本职工作，重复存一份会让库大 8%，而且万一 core.py 的原子量更新了、
        # 这里还留着旧值，就会出现「同一个分子式两个质量」的自相矛盾。
        # 界面要用质量时直接 core.monoisotopic_mass(formula)。
    print(f"   同 KEGG 编号去重：合并 {n_dedup} 个重复候选")

    # ── ④b 补脂质（LIPID MAPS LMSD） ──────────────────────────────
    # 为什么必须单独补：ChEBI 的脂质条目是 IUPAC 长名
    # （`1-hexadecanoyl-2-(9Z-octadecenoyl)-sn-glycero-3-phosphocholine`），
    # 而脂质组学的标准写法是 `PC 34:1`。LIPID MAPS 的 ABBREVIATION
    # 字段正好是这个格式。详见 build_lipids.py 文件头。
    print()
    print("④b 补脂质（LIPID MAPS LMSD）…")
    try:
        import build_lipids
        ne, aliases = build_lipids.build_lipid_entries(db)
        if ne or aliases:
            db = build_lipids.merge_into(db, ne, aliases)
            lip_meta = {
                "_source_lipid": "LIPID MAPS LMSD",
                "_license_lipid": build_lipids._LICENSE,
            }
        else:
            lip_meta = {}
    except Exception as e:                     # 脂质是可选增强，坏了不能拖垮主流程
        print(f"   ⚠️ 脂质补充失败，跳过：{type(e).__name__}: {e}")
        lip_meta = {}

    payload = {
        "_source": "ChEBI (EMBL-EBI) flat_files + chebi_lite.obo",
        "_license": "CC BY 4.0 — 可商用，需署名 https://www.ebi.ac.uk/chebi/",
        "_built": time.strftime("%Y-%m-%d"),
        "_note": ("同一分子式最多列 5 个候选，排序依据：KEGG 收录与否 → "
                  "KEGG 编号（越小越基础）→ EBI 校对星级；"
                  "脂质条目按 headgroup 常见度与氧化度排序，见 build_lipids.py。"
                  "MS1/MS2 都无法区分同分异构体，这些只是「质量相同的常见物质」，"
                  "不是鉴定结论。"),
        "compounds": db,
    }
    payload.update(lip_meta)
    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    # ── 用 gzip 存，不存明文 JSON（2026-12-23） ────────────────────
    # 实测 8.99 MB 明文 → 1.69 MB gzip（5.3 倍），而启动时多花的
    # 解压时间只有 **19 ms**（244 vs 225）。对桌面软件来说这是纯赚：
    # 安装包小 7 MB，用户感知不到延迟。
    #
    # ⚠️ 文件名保持 compounds.json.gz，读的时候必须用 gzip.open。
    out_gz = OUT + ".gz"
    blob = json.dumps(payload, ensure_ascii=False,
                      separators=(",", ":")).encode("utf-8")
    with open(out_gz, "wb") as fp:
        fp.write(gzip.compress(blob, 6))
    # 旧的明文文件要删掉，否则会被误读（两个文件都在 data/ 下）
    if os.path.exists(OUT):
        os.remove(OUT)

    size = os.path.getsize(out_gz)
    print(f"   写出 {out_gz}  {size / 1024:.0f} KB"
          f"（明文 {len(blob) / 1e6:.2f} MB，压缩比 {len(blob) / size:.1f}x）")
    print(f"   分子式 {len(db)} 个，条目 {sum(len(v) for v in db.values())} 条")
    print(f"耗时 {time.time() - t0:.1f}s")


if __name__ == "__main__":
    main()
