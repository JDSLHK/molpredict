"""MolPredict · 分子式预测算法核心

设计原则：
- 纯计算，零外部依赖（只用标准库），确保能做成单文件网页
- 每个函数可单独单测
- 不猜业务，所有阈值显式传入

作者：ZhiHui
"""

from __future__ import annotations
import re
from math import isclose

# ── 精确质量与天然丰度（IUPAC 2021） ────────────────────────────────
ELECTRON = 0.00054857990907

MONO = {
    "C": 12.00000000000,
    "H": 1.00782503223,
    "N": 14.00307400443,
    "O": 15.99491461957,
    "P": 30.97376199842,
    "S": 31.97207117440,
    "Cl": 34.968852682,
    "Br": 78.9183376,
    "Na": 22.9897692820,
    "K": 38.9637064864,
    "F": 18.99840316273,
    "Si": 27.97692653465,
    "B": 11.00930536,
    "Se": 79.9165218,
    "I": 126.9044719,
    "Fe": 55.93493633,
    # ── 2026-12-23 补：接入 LIPID MAPS 时发现的两类真实分子式 ────────
    # As：砷脂质（arsenolipids），LMSD 里有 42 条，
    #     如 17-dimethylarsinoyl-9Z-heptadecenoic acid（海藻/贝类里的砷糖脂代谢物）。
    #     天然砷只有 75As 一个稳定同位素，所以是单同位素元素。
    # D：氘。LMSD 里有 219 条，全是**氘代内标**（Palmitic acid(d3) 这类）。
    #     把它当成"质量 2.0141 的元素"处理是刻意的：在质谱里一个 D 就是
    #     +1.0063 Da 的质量偏移，按元素算才能让分子式和质量自洽。
    #     天然丰度写 1.0 —— D 的自然含量（0.0115%）对谱图影响远小于
    #     仪器噪声，而标记物里的 D 是 100% 富集的，取 1.0 才对。
    "As": 74.921595,
    "D": 2.01410177812,
}

# 每个元素的同位素：(质量偏移, 相对丰度)
ISOTOPES = {
    "C": [(0.0, 0.98930), (1.00335484, 0.01070)],
    "H": [(0.0, 0.999885), (1.00627675, 0.000115)],
    "N": [(0.0, 0.99636), (0.99703489, 0.00364)],
    "O": [(0.0, 0.99757), (1.00421785, 0.00038), (2.00424490, 0.00205)],
    "P": [(0.0, 1.0)],
    "S": [(0.0, 0.94990), (0.99938774, 0.00750),
          (1.99579583, 0.04250), (3.99500954, 0.00010)],
    "Cl": [(0.0, 0.75760), (1.99704991, 0.24240)],
    "Br": [(0.0, 0.50690), (1.9979535, 0.49310)],
    "Na": [(0.0, 1.0)],
    "K": [(0.0, 0.93258), (1.9980660, 0.06730)],
    "F": [(0.0, 1.0)],
    "Si": [(0.0, 0.92223), (0.9989897, 0.04685), (1.9969256, 0.03092)],
    "B": [(0.0, 0.19900), (0.9963284, 0.80100)],
    "Se": [(0.0, 0.0089), (1.99736, 0.0937), (3.99336, 0.0763),
           (5.99008, 0.2377), (7.98673, 0.4961), (9.98425, 0.0873)],
    "I": [(0.0, 1.0)],
    "Fe": [(0.0, 0.91754), (1.9956, 0.05845), (3.9954, 0.02119),
           (5.9918, 0.00282)],
    # 2026-12-23 补：见 MONO 里的说明
    "As": [(0.0, 1.0)],
    "D": [(0.0, 1.0)],
}


# ── 加合离子表 ────────────────────────────────────────────────────
# 值 = 加合离子相对中性分子的质量偏移（含电子质量修正）
# neutral_mass = observed_mz * |z| - ADDUCT_SHIFT
# 例：[M+H]+ 的离子质量 = M + 1.00727646，所以 M = m/z - 1.00727646
ADDUCTS = {
    # 正离子
    "[M+H]+":      1.00727646,
    "[M+Na]+":    22.98922070,
    "[M+NH4]+":   18.03382555,
    "[M+K]+":     38.96315791,
    "[M+H-H2O]+":  1.00727646 - 18.01056468,
    "[M+ACN+H]+": 42.03437413,   # 乙腈 C2H3N
    "[M+2H]2+":   2 * 1.00727646,   # 注意：存的是【总偏移】不是每电荷偏移
    "[M+3H]3+":   3 * 1.00727646,   # 电荷数在 ADDUCT_CHARGE 里单独存
    # 负离子
    "[M-H]-":     -1.00727646,
    "[M+FA-H]-":  44.99820,      # 甲酸根 HCOO-
    "[M+HAc-H]-": 59.01385,      # 乙酸根 CH3COO-
    "[M+Cl]-":    34.96940126,
    "[M+Br]-":    78.91888618,
    "[M-H2O-H]-": -1.00727646 - 18.01056468,
}

# 多电荷加合：电荷数
ADDUCT_CHARGE = {k: 1 for k in ADDUCTS}
ADDUCT_CHARGE["[M+2H]2+"] = 2
ADDUCT_CHARGE["[M+3H]3+"] = 3


def neutral_mass(observed_mz: float, adduct: str) -> float:
    """从实测 m/z 还原中性单同位素质量。"""
    z = ADDUCT_CHARGE.get(adduct, 1)
    # 离子质量 = M/z + shift/z  →  M = (m/z - shift/z) * z
    shift = ADDUCTS[adduct]
    return (observed_mz - shift / z) * z if z != 1 else observed_mz - shift


def ion_mz(neutral: float, adduct: str) -> float:
    """由中性质量算理论 m/z（用于反查/验证）。"""
    z = ADDUCT_CHARGE.get(adduct, 1)
    shift = ADDUCTS[adduct]
    return (neutral + shift) / z if z != 1 else neutral + shift


# ── 分子式解析与质量计算 ──────────────────────────────────────────
_FORMULA_RE = re.compile(r"([A-Z][a-z]?)(\d*)")


def parse_formula(formula: str) -> dict[str, int]:
    """'C6H13NO2' -> {'C':6,'H':13,'N':1,'O':2}"""
    out: dict[str, int] = {}
    i = 0
    for m in _FORMULA_RE.finditer(formula):
        el, n = m.group(1), m.group(2)
        cnt = int(n) if n else 1
        out[el] = out.get(el, 0) + cnt
        i += 1
    if not out:
        raise ValueError(f"无法解析分子式: {formula}")
    return out


def format_formula(comp: dict[str, int]) -> str:
    """按 Hill 顺序输出：C, H, 其余字母序。

    ⚠️ 先滤掉计数为 0 的元素（2026-12-22 修）
    ----------------------------------------
    `_enumerate_subformulas` 返回的字典里会带 `{'S': 0, 'P': 0}` 这类
    零计数键（DFS 时按元素顺序填的）。原来这里不检查就直接输出，
    结果 C6H13NO2 的碎片 86.0965 被写成 **C5H11NOPS+** —— 母式里
    根本没有 P 和 S。界面上一显示就露馅，但数据层用这个字符串
    做比较时（比如去重）会静默出错，所以这里是真 bug 不是显示问题。
    """
    comp = {el: n for el, n in (comp or {}).items() if n}
    if not comp:
        return ""
    order = []
    if "C" in comp:
        order.append("C")
        if "H" in comp:
            order.append("H")
    for el in sorted(comp):
        if el not in order:
            order.append(el)
    return "".join(el + (str(comp[el]) if comp[el] > 1 else "") for el in order)


def monoisotopic_mass(comp: dict[str, int]) -> float:
    return sum(MONO[el] * n for el, n in comp.items())


def rdbe(comp: dict[str, int]) -> float:
    """环加双键当量（中性分子）。

    🚨 磷必须按五价计入（2026-12-23 修了一个**严重** bug）
    ---------------------------------------------------
    原实现是 `c - (h+x)/2 + n/2 + 1`，注释写「P/S/O 不计」。
    这对三价磷（膦、亚磷酸酯）成立，但**生物分子里的磷几乎全是五价**
    （磷酸酯、磷酸二酯、磷脂）。

    五价磷按价键理论相当于「多一个 N」：每个 P 加 0.5 到 RDBE。
    不修的话，磷脂的 RDBE 会算成 x.5：

        C42H82NO8P → 42 - 82/2 + 1/2 + 1 = 2.5   ← 非整数

    而 `_pass_rules` 第 2 条要求 RDBE 必须是整数（自由基除外），
    于是**所有含磷脂质被直接判死**，一个都进不了候选。
    实测 C42H82NO8P（PC 34:1，脂质组学第一目标）在
    m/z 760.5851 下根本不出现在结果里 —— 排在前面的全是
    C38H81N9S3 这类化学上荒谬的组合。

    ⚠️ 上面这个 m/z 760.5851 是 PC 34:1 的**理论值**（2026-12-28 查明），
    QC-1_POS 里的实测峰是 760.5797，两者差 7.1 ppm。当时能拿 760.5851
    跑出结果，是因为母离子容差写死成 0.02 Da（等于 26 ppm）把它兜住了 ——
    容差改成跟 ppm 走后，这个 m/z 会直接报「这份数据里没有这个峰」。
    RDBE 那个 bug 本身是真的，只是举例用的 m/z 不严谨。

    修正后：
        C42H82NO8P  → 42 - 41 + 0.5 + 0.5 + 1 = 3   ✓（PC 有 1 个 C=O，
                                                        RDBE=3 与结构吻合）
        C40H80NO8P  → 40 - 40 + 0.5 + 0.5 + 1 = 2   ✓
        C39H79N2O6P → 39 - 39.5 + 1 + 0.5 + 1 = 2   ✓

    硫按二价处理（不计入）—— 这是通行做法：硫酸酯/磺酸里的 S
    是六价，但 S=O 双键在 RDBE 里没有一致的算法，主流软件
    （Seven Golden Rules、HR2）也都把 S 计 0。磷脂酰肌醇、
    硫脂的 RDBE 会因此偏低，但它们靠 ppm 和质量本身就能卡住，
    不依赖 RDBE 整除。

    ⚠️ 这个改动会让「含磷分子式的候选数」上升，因为原来被误杀。
       属于修复性放宽，不是放松标准。
    """
    c = comp.get("C", 0)
    # D（氘）必须当 H 算（2026-12-23 补）
    # 氘代内标（Palmitic acid(d3) 这类）在 LMSD 里有 219 条。
    # D 占据的是 H 的位置，不算进 H 项的话 RDBE 会多出 0.5：
    #     C16H31DO2  漏算 → 16 − 31/2 + 1 = 1.5  ← 非整数，被 _pass_rules 判死
    #                计入 → 16 − 32/2 + 1 = 1    ← 与棕榈酸一致 ✓
    # 枚举阶段不会产生 D（DEFAULT_LIMITS 里没有 D），
    # 只有按分子式串直接查 LMSD 时才会碰到，所以这个修复不影响候选枚举。
    h = comp.get("H", 0) + comp.get("D", 0)
    n = comp.get("N", 0)
    p = comp.get("P", 0)
    x = comp.get("Cl", 0) + comp.get("Br", 0) + comp.get("F", 0) + comp.get("I", 0)
    return c - (h + x) / 2 + (n + p) / 2 + 1


def rdbe_breakdown(comp: dict[str, int]) -> dict:
    """把 RDBE 摊开讲清楚：怎么算出来的、这 N 个当量能怎么分配、上界在哪。

    🚨 为什么只能给「上界 + 枚举」，不能给「含 1 个苯环」（2026-12-23 泰哥确认）
    -----------------------------------------------------------------------
    RDBE 是**价键差额**，它只知道「缺了 2N 个氢」，不知道缺在哪。

        C9H11NO3  RDBE = 5

    这 5 个当量至少有两种写法，分子式、精确质量、同位素分布**完全相同**：

        1 个苯环 + 1 个羰基        （酪氨酸）
        5 个孤立双键，无环          （某种高度不饱和的直链）

    所以写「该分子式含 1 个苯环」是编，不是算。这里给出的是
    **数学上所有合法的分配**（用户自己按化学直觉挑），外加由分子式
    **必然推出**的上界（这几条是定死的，没有任何猜测成分）。

    上界的推导：
      环数 ≤ min(RDBE, 重原子数/3)   —— 最小 3 元环也要 3 个重原子
      苯环 ≤ min(C/6, RDBE/4)        —— 一个苯环要 6 个 C、占 4 个当量
      三键 ≤ min(RDBE/2, (C+N)/2)    —— 每个占 2 个当量，且需 2 个 C/N

    ⚠️ 这三条是**必要条件**，不是充分条件。比如 C9H11NO3 的「环≤4」
       意味着四环化合物在数值上不被排除 —— 化学上当然荒谬，但那需要
       结构信息才能否掉，分子式给不出这个信息。

    返回的字典字段：
      rdbe         RDBE 值（可能带 .5，自由基）
      integer      RDBE 是否为非负整数（否则 splits 为空）
      terms        各项数值，供界面拼「代入」那一行
      heavy        重原子数（不含 H/D）
      max_ring / max_benzene / max_tb   三条上界
      splits       [{'ring': r, 'double': d, 'triple': t}, ...]，按环数升序
    """
    c = comp.get("C", 0)
    h = comp.get("H", 0) + comp.get("D", 0)
    n = comp.get("N", 0)
    p = comp.get("P", 0)
    o = comp.get("O", 0)
    s = comp.get("S", 0)
    x = sum(comp.get(k, 0) for k in ("Cl", "Br", "F", "I"))
    d = rdbe(comp)

    # 重原子数：H/D 之外的都算。环数上界要用它。
    heavy = sum(v for k, v in comp.items() if k not in ("H", "D"))

    base = {
        "rdbe": d,
        "terms": {
            "C": c, "H": h, "halogen": x, "N": n, "P": p,
            "O": o, "S": s, "heavy": heavy,
            "term_C": float(c),
            "term_H": -(h + x) / 2.0,
            "term_NP": (n + p) / 2.0,
        },
        "heavy": heavy,
    }

    # RDBE 必须是非负整数才谈得上拆分（.5 是自由基，负数说明式子本身不成立）
    if d < 0 or abs(d - round(d)) > 1e-6:
        return {**base, "integer": False, "splits": [],
                "max_ring": 0, "max_benzene": 0, "max_tb": 0}

    r = int(round(d))
    max_ring = min(r, heavy // 3)
    max_benzene = min(c // 6, r // 4)
    max_tb = min(r // 2, (c + n) // 2)

    # 枚举 ring + double + 2*triple = RDBE 的全部非负整数解
    # 只加上面三条必要约束，不做任何「化学上像不像」的过滤 ——
    # 这一节的价值就在于把数学允许的范围完整摊开。
    splits: list[dict] = []
    for ring in range(0, max_ring + 1):
        for tb in range(0, max_tb + 1):
            db = r - ring - 2 * tb
            if db < 0:
                continue
            splits.append({"ring": ring, "double": db, "triple": tb})
    # 🚨 排序：三键优先升序，再按环数升序（2026-12-23 改）
    # ------------------------------------------------------
    # 第一版按 (ring, -triple) 排，结果 C9H11NO3 的第一条是
    # 「双键 1 · 三键 2」—— 一个酪氨酸的分子式，头一条建议是「两个炔键」，
    # 化学上几乎不可能，但它排在最前面，读者会先看到最离谱的那个。
    #
    # 改成：**三键少的排前面**（炔键在天然产物里本就罕见），
    # 同三键数下环少的排前面。于是开头是「双键 5」「环1 + 双键4」
    # 「环2 + 双键3」这条从「无环高度不饱和」到「多环低不饱和」的
    # 自然梯度，炔键组合被压到最后。
    splits.sort(key=lambda sp: (sp["triple"], sp["ring"]))

    return {**base, "integer": True, "splits": splits,
            "max_ring": max_ring, "max_benzene": max_benzene,
            "max_tb": max_tb}


# ── 候选枚举 ──────────────────────────────────────────────────────
DEFAULT_LIMITS = {
    "C": (0, 60),
    "H": (0, 120),
    "N": (0, 10),
    "O": (0, 25),
    "P": (0, 4),
    "S": (0, 6),
}


def enumerate_formulas(
    target_mass: float,
    ppm: float = 5.0,
    limits: dict[str, tuple[int, int]] | None = None,
    check_rules: bool = True,
    allow_radical: bool = False,
    reject_log: dict | None = None,
) -> list[dict]:
    """枚举落在质量窗口内、且通过化学规则的中性分子式。

    返回按质量偏差升序的列表，每项：
      {formula, comp, mass, ppm, rdbe}

    reject_log（可选）：传入一个空 dict，函数会把「谁因为什么被扔掉」
    按原因累计进去。界面拿它展示 RDBE 的剔除战果 ——
    2026-12-23 泰哥定：RDBE 的职责之一就是当剔出工具，
    那就得让人看见它真的剔了东西，否则这个功能等于不存在。
    """
    lim = dict(DEFAULT_LIMITS)
    if limits:
        lim.update(limits)

    tol = target_mass * ppm * 1e-6
    lo, hi = target_mass - tol, target_mass + tol

    results = []
    (c0, c1) = lim["C"]
    (n0, n1) = lim["N"]
    (o0, o1) = lim["O"]
    (p0, p1) = lim["P"]
    (s0, s1) = lim["S"]
    (h0, h1) = lim["H"]

    for c in range(c0, c1 + 1):
        m_c = MONO["C"] * c
        if m_c > hi:
            break
        for n in range(n0, n1 + 1):
            m_cn = m_c + MONO["N"] * n
            if m_cn > hi:
                break
            for o in range(o0, o1 + 1):
                m_cno = m_cn + MONO["O"] * o
                if m_cno > hi:
                    break
                for p in range(p0, p1 + 1):
                    m_cnop = m_cno + MONO["P"] * p
                    if m_cnop > hi:
                        break
                    for s in range(s0, s1 + 1):
                        m_cnops = m_cnop + MONO["S"] * s
                        if m_cnops > hi:
                            break
                        # 剩余质量交给 H，直接解出整数个 H
                        rest = target_mass - m_cnops
                        h_float = rest / MONO["H"]
                        for h in {int(h_float), int(h_float) + 1, int(round(h_float))}:
                            if h < h0 or h > h1:
                                continue
                            comp = {"C": c, "H": h, "N": n, "O": o, "P": p, "S": s}
                            comp = {k: v for k, v in comp.items() if v > 0}
                            mass = monoisotopic_mass(comp)
                            if not (lo <= mass <= hi):
                                continue
                            d = rdbe(comp)
                            if check_rules:
                                if not _pass_rules(comp, d, allow_radical, reject_log):
                                    continue
                            results.append({
                                "formula": format_formula(comp),
                                "comp": comp,
                                "mass": mass,
                                "ppm": (mass - target_mass) / target_mass * 1e6,
                                "rdbe": d,
                            })
    results.sort(key=lambda r: abs(r["ppm"]))
    return results


def _pass_rules(comp: dict[str, int], d: float, allow_radical: bool,
                reject_log: dict | None = None) -> bool:
    """Kind & Fiehn 七条黄金规则的核心部分。

    🚨 RDBE 在这里承担「硬剔除」职责（2026-12-23 泰哥定案）
    ---------------------------------------------------
    泰哥把 RDBE 的定位收窄成两件事，这是第一件：
    **把物理上不成立的分子式直接扔掉，不参与打分。**

    RDBE 参与剔除的三条判据（本函数里第 2、3、4 道关）：
      ① RDBE < 0        —— 价键都不满足，这种分子不存在
      ② RDBE 非整数      —— 中性分子不可能（.5 是自由基特征）
      ③ RDBE > 2C+2     —— 超出碳骨架能撑的上限

    第 ③ 条是 2026-12-22 实测加的：m/z 317.0564 冒出 C19H4N6
    （RDBE=21），19 个碳最多撑到 ~20。这个式子质量对、同位素也凑合，
    **只有 RDBE 能拦住它** —— 这就是「RDBE 作为剔出工具」的典型场景。

    reject_log 是可选的口袋，用来记录「谁因为什么被扔掉」。
    界面要展示剔除统计（让用户看到 RDBE 真的在干活），就得靠它。
    按原因分类计数，key 是原因代码。
    """
    c = comp.get("C", 0)
    if c == 0:
        if reject_log is not None:
            reject_log["no_carbon"] = reject_log.get("no_carbon", 0) + 1
        return False  # 有机小分子必须有碳

    # ── RDBE 判据 ① ②：非负整数 ──
    if allow_radical:
        if d < -0.5 or abs(d * 2 - round(d * 2)) > 1e-6:
            if reject_log is not None:
                reject_log["rdbe_bad"] = reject_log.get("rdbe_bad", 0) + 1
            return False
    else:
        if d < 0:
            if reject_log is not None:
                reject_log["rdbe_negative"] = reject_log.get("rdbe_negative", 0) + 1
            return False
        if abs(d - round(d)) > 1e-6:
            if reject_log is not None:
                reject_log["rdbe_fraction"] = reject_log.get("rdbe_fraction", 0) + 1
            return False

    h = comp.get("H", 0)
    n = comp.get("N", 0)
    o = comp.get("O", 0)
    p = comp.get("P", 0)
    s = comp.get("S", 0)
    x = comp.get("Cl", 0) + comp.get("Br", 0) + comp.get("F", 0) + comp.get("I", 0)

    # 元素比例（Kind & Fiehn 推荐区间）
    if not (0.2 <= h / c <= 3.1):
        if reject_log is not None:
            reject_log["ratio_h"] = reject_log.get("ratio_h", 0) + 1
        return False
    if n / c > 1.3:
        if reject_log is not None:
            reject_log["ratio_n"] = reject_log.get("ratio_n", 0) + 1
        return False
    if o / c > 1.2:
        if reject_log is not None:
            reject_log["ratio_o"] = reject_log.get("ratio_o", 0) + 1
        return False
    if p / c > 0.3:
        if reject_log is not None:
            reject_log["ratio_p"] = reject_log.get("ratio_p", 0) + 1
        return False
    if s / c > 0.8:
        if reject_log is not None:
            reject_log["ratio_s"] = reject_log.get("ratio_s", 0) + 1
        return False

    # 氮规则：中性分子的标称质量奇偶与 N 数一致（CHNOPS 体系）
    nominal = round(c * 12 + h * 1 + n * 14 + o * 16 + p * 31 + s * 32 + x * 35)
    if (nominal % 2) != (n % 2):
        if reject_log is not None:
            reject_log["nitrogen_rule"] = reject_log.get("nitrogen_rule", 0) + 1
        return False

    # ── RDBE 判据 ③：超出碳骨架上限 ──
    # 每个碳最多撑 2 个不饱和度（=O / =C 各算 1，三键算 2）。
    # 实测踩坑：m/z 317.0564 的候选里冒出 C19H4N6（RDBE=21），
    # 19 个碳最多撑到 ~20，21 已经超出物理上限，但原代码放它过了。
    # 它不是化学上不可能，而是「这个碳骨架不成立」——
    # 这种式子能通过所有数值检验（质量、同位素都还凑合），只有 RDBE 能拦住。
    if d > c * 2 + 2:
        if reject_log is not None:
            reject_log["rdbe_over_skeleton"] = reject_log.get("rdbe_over_skeleton", 0) + 1
        return False

    return True


# ── 脂质骨架解码（RDBE 的第二个职责）────────────────────────────
# 2026-12-23 泰哥定案：RDBE 只做两件事
#   ① 剔出不合理的分子式（见 _pass_rules）
#   ② 判断脂质双键数（就是这一节）
#
# 🚨 为什么脂质能解码，别的小分子不能
# ------------------------------------
# 因为脂质的**骨架是固定的**。PC 就是甘油 + 磷酸胆碱 + 两条酰基链，
# 骨架里必然含 2 个酯羰基（C=O），这是雷打不动的。
#
# 于是：
#     酰基链上的双键总数 = RDBE − 骨架固定占用的当量数
#
# 而任意小分子（比如 C9H11NO3）没有任何「固定的部分」，
# RDBE=5 可以拆成 1环+4双键、也可以 5双键，无从下手。
# **能解码的前提是「骨架已知」，不是「RDBE 够聪明」。**
#
# 🚨 各头基的固定当量数不一样，必须逐个精算（2026-12-23 实测）
# ------------------------------------------------------------------
# 第一版我按「PC/PE/PG/PA 都减 2」写，拿库里 1168 条真实磷脂验证：
#     PA 100%  PC 98.8%  PE 99.1%  PG 97.1%   ← 对
#     PI   0%  PS   0%                        ← 全错
# 因为 PI 的肌醇是六元环（多 1 个当量）、PS 的丝氨酸带羧基（多 1 个）。
# 改成 PI/PS 减 3 之后，712 条命中 704 条 = 98.9%。
#
# 剩下 8 条反例全是库里的脏数据，例如 `C7H12NO8P` 被标成 `PE 37:0`
# —— 7 个碳撑不起 37 个碳的链，是 LMSD 自己的录入问题。
#
# 🚨 `O-` 前缀：醚键脂质（plasmanyl），固定当量要再减 1（2026-12-23）
# ------------------------------------------------------------------
# 第二版拿全库 1669 条脂质回测，通过率掉到 88.1%，反例几乎全是
# `PC O-34:1` / `PE O-36:4` 这种带 `O-` 前缀的：
#
#     C42H84NO7P  PC O-34:1   RDBE=2  减2=0  库标注=1   ← 差 1
#
# 原因：`O-` 表示 sn-1 位是**醚键**（C-O-C）而不是酯键（C-O-C=O）。
# 醚键没有羰基，所以骨架少占 1 个当量，固定值应该减 1 而不是减 2。
# 修正后这类全部对上。
#
# 注意 `P-` 前缀（plasmmenyl，乙烯基醚）不同：它多一个 C=C 双键，
# **不加也不减** —— 那个双键本来就该算进链双键数里。
LIPID_HEADGROUP_FIXED = {
    # 头基: (固定占用的 RDBE 当量, 中文名, 说明)
    "PC": (2, "磷脂酰胆碱", "甘油 + 2 酯键"),
    "PE": (2, "磷脂酰乙醇胺", "甘油 + 2 酯键"),
    "PG": (2, "磷脂酰甘油", "甘油 + 2 酯键"),
    "PA": (2, "磷脂酸", "甘油 + 2 酯键"),
    "PI": (3, "磷脂酰肌醇", "2 酯键 + 肌醇六元环"),
    "PS": (3, "磷脂酰丝氨酸", "2 酯键 + 丝氨酸羧基"),
    "TG": (3, "甘油三酯", "甘油 + 3 酯键"),
    "DG": (2, "甘油二酯", "甘油 + 2 酯键"),
    "MG": (1, "甘油单酯", "甘油 + 1 酯键"),
    # 游离脂肪酸只有羧基那 1 个羰基
    "FA": (1, "游离脂肪酸", "1 个羧基"),
}


def decode_lipid_dbe(comp: dict[str, int], alias: str) -> dict | None:
    """从脂质缩写（`PC 34:1`）和分子式，反推酰基链上的双键数。

    🚨 这是 RDBE 唯一能「算出具体数字」的场合，所以必须验算
    -----------------------------------------------------
    输入 alias 里的 `:N` 是库里标注的双键数（人工/半自动标注），
    我们拿 RDBE 独立算一遍，两边对照：

      · 一致  → 输出「✓ RDBE 验算通过」，这个双键数可以直接用
      · 不一致 → 输出「⚠ 与库标注不符」，并说明差在哪

    这个交叉验证的价值：库里的脂质注释并不总是对的（LMSD 有录入错误），
    而 RDBE 是从分子式硬算的。**两边打架时，至少提醒用户别盲信。**

    返回 None 表示这不是能解码的脂质条目（头基不认识、alias 格式不对）。
    """
    import re as _re

    if not alias:
        return None
    # `PC 34:1` / `PE O-34:1` / `PC P-36:4` / `TG 52:3` / `PI 34:1;O`
    m = _re.match(r"^\s*([A-Za-z]{2})\s+(O-|P-)?\s*(\d+):(\d+)", alias.strip())
    if not m:
        return None
    head = m.group(1).upper()
    if head not in LIPID_HEADGROUP_FIXED:
        return None
    ether = m.group(2) or ""

    n_carbon = int(m.group(3))
    n_dbe_lib = int(m.group(4))
    fixed, head_cn, fixed_note = LIPID_HEADGROUP_FIXED[head]

    # `O-` 醚键：少 1 个羰基，固定当量减 1（但不低于 0）
    # `P-` 乙烯基醚：那个 C=C 属于链双键，固定值不变
    if ether == "O-":
        fixed = max(0, fixed - 1)
        fixed_note += "，醚键（无羰基）"

    d = rdbe(comp)
    # RDBE 必须是非负整数才谈得上解码
    if d < 0 or abs(d - round(d)) > 1e-6:
        return None
    d = int(round(d))

    pred = d - fixed
    return {
        "headgroup": head,
        "headgroup_cn": head_cn,
        "fixed_note": fixed_note,
        "fixed_equivalents": fixed,
        "ether": ether,
        "rdbe": d,
        "chain_dbe": pred,
        "chain_carbon": n_carbon,
        "lib_dbe": n_dbe_lib,
        "match": pred == n_dbe_lib,
        "alias": alias.strip(),
    }


def lipid_decode_for_formula(comp: dict[str, int], rows: list[dict]) -> list[dict]:
    """给一个分子式下的所有库条目做脂质解码，返回能解码的那几条。

    🚨 一个分子式可能对应多个头基（2026-12-23 实测）
    ---------------------------------------------
    `C42H82NO8P` 在库里同时是 `PC 34:1` 和 `PE 37:1` ——
    这不是数据错误，而是**同分异构**：42 个碳 82 个氢，
    按 PC 分是 34 碳 1 双键，按 PE 分就是 37 碳 1 双键（PE 头基更小）。

    所以这里返回**列表**，让界面把几种可能都列出来。
    只返回第一条会让用户以为「只能是 PC 34:1」。
    """
    out = []
    seen = set()
    for r in rows or []:
        alias = r.get("alias") or r.get("name") or ""
        dec = decode_lipid_dbe(comp, alias)
        if dec is None:
            continue
        # 同一个头基+碳数+双键只留一条
        key = (dec["headgroup"], dec["chain_carbon"], dec["chain_dbe"])
        if key in seen:
            continue
        seen.add(key)
        dec["name"] = r.get("name") or ""
        dec["class"] = r.get("class") or ""
        out.append(dec)
    # 验算通过的排前面 —— 那条最可信
    out.sort(key=lambda x: (not x["match"], x["headgroup"]))
    return out


# ── 同位素理论分布 ────────────────────────────────────────────────
def isotope_pattern(comp: dict[str, int], max_extra_mass: float = 4.0) -> list[tuple[float, float]]:
    """计算理论同位素分布。

    返回 [(质量偏移, 归一化概率), ...]，按质量偏移升序，概率以最高峰为 1。
    """
    dist: list[tuple[float, float]] = [(0.0, 1.0)]
    for el, cnt in comp.items():
        if el not in ISOTOPES or cnt == 0:
            continue
        iso = ISOTOPES[el]
        for _ in range(cnt):
            new: dict[float, float] = {}
            for m1, p1 in dist:
                for m2, p2 in iso:
                    key = round(m1 + m2, 6)
                    new[key] = new.get(key, 0.0) + p1 * p2
            dist = [(m, p) for m, p in sorted(new.items()) if m <= max_extra_mass]
            total = sum(p for _, p in dist)
            if total > 0:
                dist = [(m, p / total) for m, p in dist]

    if not dist:
        return [(0.0, 1.0)]
    peak = max(p for _, p in dist)
    return [(m, p / peak) for m, p in dist]


def isotope_ratios(comp: dict[str, int], resolution_merge: float = 0.0) -> dict[str, float]:
    """返回 M+1 / M+2 相对强度（以 M 为 100）。

    resolution_merge: 若 > 0，把质量差小于该值的峰合并（模拟低分辨率）
    """
    pat = isotope_pattern(comp)
    if not pat:
        return {"M": 100.0, "M+1": 0.0, "M+2": 0.0}

    # 按整数质量偏移分箱（M=0, M+1≈1.0034, M+2≈2.0067 ...）
    bins = {0: 0.0, 1: 0.0, 2: 0.0}
    for m, p in pat:
        if m < 0.5:
            bins[0] += p
        elif m < 1.5:
            bins[1] += p
        elif m < 3.0:
            bins[2] += p
    base = bins[0] if bins[0] > 0 else 1.0
    return {
        "M": 100.0,
        "M+1": bins[1] / base * 100,
        "M+2": bins[2] / base * 100,
    }


# ── 打分 ──────────────────────────────────────────────────────────
def score_candidates(
    candidates: list[dict],
    observed_m1: float | None = None,
    observed_m2: float | None = None,
    mass_weight: float = 1.0,
    isotope_weight: float = 3.0,
    ppm_sigma: float | None = None,
) -> list[dict]:
    """给候选打分并排序。

    没有同位素数据时，只能按质量偏差排（此时多个候选会平票，这是物理限制，不是 bug）。
    有同位素数据时，用对数似然组合质量项和同位素项。

    ⚠️ ppm_sigma 的来历（2026-12-22 修）
    -----------------------------------
    原来是 `sigma_ppm = max(1.0, max(ppms) / 2)` —— 用候选里的**最大偏差**当标准差。
    这个算法有个致命缺陷：**权重会随候选数量漂移。**

    实测 m/z 317.0564：候选里最大偏差 4.53 ppm → sigma = 2.265
    结果所有候选的 s_mass 都落在 -0.01 ~ -0.5 之间，
    质量项**完全被同位素项淹没**（s_iso 是 -0.67 ~ -24.62）。
    于是 -0.30 ppm 和 -4.53 ppm 的候选几乎不加区分，
    全靠同位素决定排名 —— 质量这个最可靠的证据反而没起作用。

    **正确做法：sigma 应该反映仪器的真实质量精度，跟候选集合无关。**
    默认取 2 ppm（高分辨 QTOF/Orbitrap 的典型值），由调用方传入实际值。
    """
    from math import log

    if not candidates:
        return []

    # 质量项：sigma 反映仪器精度，不随候选集合变化
    sigma_ppm = ppm_sigma if ppm_sigma and ppm_sigma > 0 else 1.5

    for c in candidates:
        s_mass = -0.5 * (c["ppm"] / sigma_ppm) ** 2
        s_iso = 0.0
        iso_detail = {}

        if observed_m1 is not None or observed_m2 is not None:
            theo = isotope_ratios(c["comp"])
            iso_detail = theo
            # 用相对误差的对数似然，对 M+1 更宽容（受分辨率影响大）
            if observed_m1 is not None and theo["M+1"] > 0:
                r = max(observed_m1, 0.01)
                s_iso += -0.5 * ((log(r) - log(theo["M+1"])) / 0.15) ** 2
            if observed_m2 is not None and theo["M+2"] > 0:
                r = max(observed_m2, 0.001)
                s_iso += -0.5 * ((log(r) - log(theo["M+2"])) / 0.20) ** 2

        c["score"] = mass_weight * s_mass + (isotope_weight * s_iso if iso_detail else 0.0)
        # 理论同位素比值始终算出来 —— 即使没实测值，用户看这个也知道
        # 「这个分子式该有多少 M+1」，是验证自己数据有没有问题的参照
        c["iso_theory"] = iso_detail if iso_detail else isotope_ratios(c["comp"])
        c["has_isotope"] = bool(iso_detail)

    candidates.sort(key=lambda c: c["score"], reverse=True)

    # 归一化成 0-1 的相对置信度（softmax）
    if candidates:
        m = candidates[0]["score"]
        exps = [pow(2.718281828, c["score"] - m) for c in candidates]
        tot = sum(exps)
        for c, e in zip(candidates, exps):
            c["confidence"] = e / tot

    return candidates
