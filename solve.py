"""统一入口：给一个 m/z，出一份结论。

这是整个软件对外唯一需要调用的函数。界面层只管收参数、显示结果，
所有判断逻辑都在这里。

设计原则（泰哥 2026-12-22 定）
----------------------------
1. **输入极简**：m/z + 离子模式，就这两个是必填的。
2. **文件可选**：给了 .raw/.mzXML 就自动多用同位素和 MS2，不给也能出结果。
3. **不猜加合物**：用户选 POS/NEG，程序给出「默认 + 备选」，
   并明确说清「换了加合物假设，答案会变」。这是诚实，不是偷懒。
4. **可信度必须说**：没同位素时 m/z>400 不准，界面要写明，不许装成算出答案了。
"""

from __future__ import annotations

import core

# 每种离子模式的默认加合物 + 备选（按实际出现频率排序）
ADDUCT_CHOICES = {
    "POS": [
        ("[M+H]+", "质子化，最常见"),
        ("[M+Na]+", "钠加合，糖苷/脂质常见"),
        ("[M+NH4]+", "铵加合，脂肪酸/脂质常见"),
        ("[M+K]+", "钾加合，较少见"),
        ("[M+2H]2+", "双电荷，肽/大分子"),
    ],
    "NEG": [
        ("[M-H]-", "去质子化，最常见"),
        ("[M+FA-H]-", "甲酸加合，流动相含甲酸时常见"),
        ("[M+HAc-H]-", "乙酸加合，流动相含乙酸时常见"),
        ("[M+Cl]-", "氯加合，氯仿/盐酸体系"),
    ],
}

# 各模式默认选哪个
DEFAULT_ADDUCT = {"POS": "[M+H]+", "NEG": "[M-H]-"}

# 可信度门槛：超过这个质量，仅靠 m/z 已经不可靠
MASS_RELIABLE_NO_ISOTOPE = 400

# 候选式超过这个数量就不列了，免得界面刷屏
MAX_CANDIDATES_SHOWN = 20


def solve(
    mz: float,
    polarity: str = "POS",
    adduct: str | None = None,
    ppm: float = 5.0,
    observed_m1: float | None = None,
    observed_m2: float | None = None,
    formula_lim: float | None = None,
    ppm_sigma: float | None = None,
) -> dict:
    """给一个实测 m/z，出候选分子式。

    参数
    ----
    mz : 实测 m/z（4 位小数）
    polarity : "POS" 或 "NEG"
    adduct : 加合物，None 则用该模式的默认值
    ppm : 质量容差（搜索窗口）
    observed_m1, observed_m2 : 实测同位素相对强度（%），有就传，能大幅提升准确度
    formula_lim : 只接受某个固定分子式时传（用于验证）
    ppm_sigma : 质量项的仪器精度（ppm）。None 用默认 2.0。
                **不要用搜索窗口 ppm 当 sigma** —— 窗口是「允许进来的范围」，
                sigma 是「正常应该多准」，两者差一个量级。

    返回
    ----
    {
      "query": {...},            # 回显输入
      "neutral_mass": float,     # 还原的中性质量
      "candidates": [...],       # 排序后的候选，带 confidence
      "reliability": "high"|"medium"|"low",
      "reliability_note": str,   # 一句人话解释可信度
      "adduct_alternatives": [...],  # 换加合物会怎样
      "warnings": [...],
    }
    """
    pol = polarity.upper()
    if pol not in ("POS", "NEG"):
        return {"error": f"离子模式只能是 POS 或 NEG，收到的是 {polarity!r}"}

    if adduct is None:
        adduct = DEFAULT_ADDUCT[pol]
    elif adduct not in core.ADDUCTS:
        return {"error": f"不认识的加合物 {adduct!r}"}
    else:
        # 检查加合物和模式是否矛盾
        if pol == "POS" and adduct in ("[M-H]-", "[M+FA-H]-", "[M+HAc-H]-", "[M+Cl]-", "[M+Br]-", "[M-H2O-H]-"):
            return {"error": f"{adduct} 是负离子加合物，不能配 POS 模式"}
        if pol == "NEG" and adduct in ("[M+H]+", "[M+Na]+", "[M+NH4]+", "[M+K]+", "[M+2H]2+", "[M+3H]3+", "[M+ACN+H]+"):
            return {"error": f"{adduct} 是正离子加合物，不能配 NEG 模式"}

    warnings: list[str] = []

    # ---- 1. 还原中性质量 ----
    try:
        neutral = core.neutral_mass(mz, adduct)
    except Exception as e:
        return {"error": f"中性质量换算失败：{e}"}

    if neutral <= 0:
        return {"error": f"m/z {mz} 对 {adduct} 来说太小，换算出的中性质量是 {neutral:.4f}"}

    # ---- 2. 枚举候选式 ----
    has_iso = observed_m1 is not None or observed_m2 is not None
    # reject_log 收账「谁被扔掉了、因为什么」（2026-12-23）
    # RDBE 的职责之一是当剔出工具，那就得让人看见它剔了东西。
    # 这个 dict 会一路传到界面，展示成「候选体检报告」。
    reject_log: dict = {}
    cands = core.enumerate_formulas(neutral, ppm=ppm, reject_log=reject_log)
    if not cands:
        return {
            "query": {"mz": mz, "polarity": pol, "adduct": adduct, "ppm": ppm,
                      "has_isotope": has_iso},
            "neutral_mass": neutral,
            "top_formula": None,
            "top_confidence": 0.0,
            "candidates": [],
            "n_candidates_total": 0,
            "reliability": "low",
            "reliability_note": "没有找到任何符合化学规则的分子式",
            "adduct_alternatives": [],
            "error": f"在 {neutral:.4f} ± {ppm} ppm 内没有找到任何符合化学规则的分子式",
            "warnings": ["可能是加合物选错了，或者这个峰不是单分子离子"],
            # ⚠️ 键集合必须和正常返回一致（2026-12-23）
            # 全部候选被剔光恰恰是**最该看剔除账本**的时候 ——
            # 用户会问「为什么一个都没有？」，答案就在这个账本里。
            "reject_log": reject_log,
            "rdbe_pruned": _summarize_reject(reject_log),
            "lipid_decode": [],
            # ⚠️ isotope 也要在错误分支里存在（2026-12-24）
            # 键集合随状态变化是前面踩过的坑（top_formula 那次 KeyError），
            # 这里照同样的规矩办。
            "isotope": None,
        }

    # ---- 3. 打分 ----
    cands = core.score_candidates(
        cands, observed_m1=observed_m1, observed_m2=observed_m2,
        ppm_sigma=ppm_sigma,
    )

    # ---- 4. 可信度评估 ----
    reliability, note = _assess_reliability(
        neutral, len(cands), has_iso, cands,
        observed_m1=observed_m1, observed_m2=observed_m2,
    )
    if not has_iso and neutral > MASS_RELIABLE_NO_ISOTOPE:
        warnings.append(
            f"没有同位素信息，{neutral:.0f} Da 这个质量下候选太多，"
            f"排名第一不代表答案。强烈建议提供 .raw 让程序提取同位素峰。"
        )
    # 注意：「没有二级谱」这条提示不在这里加 —— 这个函数不碰文件，
    # 不知道有没有 MS2。放在 solve_from_file 末尾，真的没 MS2 时才说。
    # （2026-12-22 修：原来无条件加，明明用上了 MS2 还提示没有，自相矛盾）

    # ---- 5. 换加合物会怎样（让用户看到这个选择有多重要）----
    alts = _adduct_alternatives(mz, pol, adduct, ppm)

    top = cands[0] if cands else None

    # ── 构造 isotope 段（2026-12-24 修）──────────────────────────
    # 🚨 这是一个真 bug，被 --selftest 抓出来的
    # ------------------------------------------------
    # grade_result() 从 res["isotope"]["isotopes"] 里读实测同位素强度，
    # 但这个键**只在 solve_from_file() 里才被构造** —— 走纯 solve() 路径
    # （用户自己填 M+1/M+2，不读文件）时，键根本不存在，于是
    # grade_result 认为「没有实测同位素」，isotope 项直接判 0。
    #
    # 实测症状：solve(317.0564, observed_m1=10.98, observed_m2=1.77)
    #   打了 25 分（同位素 0 分，note 说「理论 12.6% 但实测没有这个峰」）
    #   同一份数据走文件路径是 64 分。**同一组输入两个答案，这是不能接受的。**
    #
    # 修法：在 solve() 里也构造同样结构的 isotope 字典。
    # 字段跟 solve_from_file 保持一致，grade_result 不需要改。
    isotope = None
    if has_iso:
        isotope = {
            "isotopes": [],       # 下面填
            "shape": None,
            "shape_notes": [],
            "source": "manual",   # 用户手填的，不是程序提的
            # ⚠️ 下面三个键是 format_result 需要的（2026-12-24）
            # 少一个就在「导出报告」时 KeyError。宁可给个诚实的默认值，
            # 也不要让报告生成炸掉 —— 用户此刻最需要的正是那份报告。
            "seed_rel_to_base": 100.0,   # 手填时 M 必然是基准，就是 100%
            "charge": 1,                 # 手填接口不支持多电荷
            "quality": "manual",         # 告诉报告：这不是程序判的形状
        }
        # M 是基准，恒为 100%
        if observed_m1 is not None:
            isotope["isotopes"].append({"label": "M", "rel": 100.0})
            isotope["isotopes"].append({"label": "M+1", "rel": observed_m1})
        if observed_m2 is not None:
            # 只有 M+1 没填、直接填 M+2 的情况下，M 还没加过
            if not any(d["label"] == "M" for d in isotope["isotopes"]):
                isotope["isotopes"].append({"label": "M", "rel": 100.0})
            isotope["isotopes"].append({"label": "M+2", "rel": observed_m2})

    # 候选式化学上可疑时提醒（不移除，只说明）
    if top:
        caveat = _chemistry_caveat(top["comp"])
        if caveat:
            warnings.insert(
                0,
                f"排第一的 {top['formula']} 化学上可疑：{caveat}。"
                f"如果它是唯一候选，更可能说明这个峰不是单分子离子"
                f"（源内碎裂/多聚体/加合物选错），而不是真的找到了它。"
            )

    return {
        "query": {
            "mz": mz,
            "polarity": pol,
            "adduct": adduct,
            "ppm": ppm,
            "has_isotope": has_iso,
        },
        "neutral_mass": neutral,
        # ⚠️ isotope 段：没传同位素时是 None，不是 {}（2026-12-24）
        # grade_result 判断「有没有同位素」靠的是这个键的内容，
        # 给个空 dict 和给 None 效果一样，但 None 语义更清楚。
        "isotope": isotope,
        # ⚠️ 这两个键必须始终存在，即使是 None（2026-12-22 修）
        # 原来候选为空时返回的字典没有 top_formula，
        # _attach_ms2 里 `res["top_formula"]` 直接 KeyError 崩掉。
        # **字典的键集合不该随数据状态变化** —— 调用方有能力处理 None，
        # 但没法处理键不存在。
        "top_formula": top["formula"] if top else None,
        "top_confidence": top["confidence"] if top else 0.0,
        "candidates": cands[:MAX_CANDIDATES_SHOWN],
        "n_candidates_total": len(cands),
        "reliability": reliability,
        "reliability_note": note,
        "adduct_alternatives": alts,
        "warnings": warnings,
        # ── RDBE 的两项产出（2026-12-23 泰哥定案：只做这两件事）──
        # ① 剔除了什么：按原因计数的账本
        # ② 脂质双键解码：只有能识别出固定骨架的才有
        "reject_log": reject_log,
        "rdbe_pruned": _summarize_reject(reject_log),
        "lipid_decode": _lipid_decode_for_candidates(cands[:MAX_CANDIDATES_SHOWN]),
    }


def _summarize_reject(log: dict) -> dict:
    """把 _pass_rules 的原始计数翻译成人类看得懂的账本。

    🚨 只统计 RDBE 负责的那一条，不把别的规则混进来（2026-12-23）
    ----------------------------------------------------------
    候选被扔掉的原因有六七种（氢碳比、氮规则、元素比例…），
    但**只有三条是 RDBE 的功劳**：负数、非整数、超碳骨架。

    如果这一页把「氢碳比不合格 1234 个」也算进 RDBE 的战果，
    那是在虚报功绩 —— 用户会以为 RDBE 剔了 1234 个，
    实际上那 1234 个跟 RDBE 毫无关系。

    所以分成两组：rdbe_* 是 RDBE 的，其余单列成「其他化学规则」。
    """
    RDBE_KEYS = {
        "rdbe_negative": ("RDBE 为负", "价键都不满足，这种分子不存在"),
        "rdbe_fraction": ("RDBE 非整数", "中性分子不可能有 .5 个不饱和度"),
        "rdbe_bad": ("RDBE 异常（自由基模式）", "既不是整数也不是 .5"),
        "rdbe_over_skeleton": ("超出碳骨架上限", "每个碳最多撑 2 个不饱和度"),
    }
    OTHER_KEYS = {
        "no_carbon": ("没有碳原子", "有机分子式至少要有一个 C"),
        "ratio_h": ("氢碳比超出 0.2–3.1", "Kind & Fiehn 的经验区间，超出即不可能"),
        "ratio_n": ("氮碳比 > 1.3", "含氮量再高就超出常见有机分子的范围"),
        "ratio_o": ("氧碳比 > 1.2", "同上，多氧小分子（如糖）也在区间内"),
        "ratio_p": ("磷碳比 > 0.3", "磷脂/磷酸酯的磷占比都远低于此"),
        "ratio_s": ("硫碳比 > 0.8", "同上"),
        "nitrogen_rule": ("违反氮规则（标称质量奇偶不符）",
                          "含奇数个 N 的分子，标称质量必为奇数"),
    }

    rdbe_items = []
    n_rdbe = 0
    for k, (label, why) in RDBE_KEYS.items():
        n = log.get(k, 0)
        if n:
            rdbe_items.append({"reason": label, "why": why, "count": n})
            n_rdbe += n
    rdbe_items.sort(key=lambda x: -x["count"])

    other_items = []
    n_other = 0
    for k, (label, why) in OTHER_KEYS.items():
        n = log.get(k, 0)
        if n:
            other_items.append({"reason": label, "why": why, "count": n})
            n_other += n
    other_items.sort(key=lambda x: -x["count"])

    return {
        "rdbe_total": n_rdbe,
        "rdbe_items": rdbe_items,
        "other_total": n_other,
        "other_items": other_items,
        "grand_total": n_rdbe + n_other,
    }


def _lipid_decode_for_candidates(cands: list[dict]) -> list[dict]:
    """给候选里的每个分子式做脂质解码，返回能解出来的那些。

    🚨 为什么要做全部候选，不只做 Top1（2026-12-23）
    ---------------------------------------------
    RDBE 挑不出正确答案（实测 PC 34:1 和 C38H81N9S3 的 RDBE 都是 3.0），
    但它能对**每一个**候选给出「如果它是 PC，那双键数是几个」。

    这个信息独立于打分：用户可能因为别的原因怀疑 Top1，
    想看看第 3 名如果成立会是什么脂质 —— 那就得每个候选都算。

    返回按候选顺序排列（保持和主表一致），每项：
      {"formula": ..., "rank": 名次, "decodes": [decode_lipid_dbe 的结果...]}
    """
    try:
        import compound_name
    except Exception:
        return []

    out = []
    for i, c in enumerate(cands, 1):
        f = c.get("formula")
        comp = c.get("comp") or {}
        if not f or not comp:
            continue
        try:
            rows = compound_name.lookup(f, limit=8)
        except Exception:
            continue
        decs = core.lipid_decode_for_formula(comp, rows)
        if decs:
            out.append({"formula": f, "rank": i, "decodes": decs})
    return out


def _chemistry_caveat(comp: dict[str, int]) -> str | None:
    """候选式在化学上可疑时给一句提醒。返回 None 表示没什么好说的。

    ⚠️ 这条判据第一版写错了（2026-12-22 界面验证时发现）
    ------------------------------------------------
    第一版写「含 2 个磷，代谢物里很罕见」—— **这是错的**。
    ATP 有 3 个磷、NAD/NADP 有 2 个、FAD 有 2 个、焦磷酸酯类有一堆。
    2 个磷在核苷酸/辅酶里非常常见，根本不是罕见特征。

    更糟的是它把正确结果也警告了：m/z 317.0564 的 C10H14N4O4P2
    质量偏差 -0.30 ppm、同位素 M+2 实测 1.8% vs 理论 1.6% 高度吻合，
    是个好结果，却因为「2 个磷」被判可疑。**假警报比不报警更糟 ——
    它会让用户学会忽略警告。**

    **教训：写化学判据前先问「有没有常见反例」。**
    有反例的判据不能当警示规则用。

    现在只保留真正离谱的情况，其中最有说服力的一条是：
    **磷必须带氧。** 有机磷几乎总是磷酸酯/膦酸酯（P 上挂 O），
    C11H22P2 这种「一个氧都没有、两个磷直接连碳」的结构不存在于天然界。
    """
    if not comp:
        return None
    c = comp.get("C", 0)
    n_p = comp.get("P", 0)
    n_o = comp.get("O", 0)
    n_s = comp.get("S", 0)
    notes = []

    # 最硬的一条：有机磷必须有氧
    # 磷酸酯/膦酸酯/磷酸酐全都有 P-O 键。没有氧的有机磷不存在于生物体系。
    if n_p > 0 and n_o == 0:
        notes.append(
            f"含 {n_p} 个磷却一个氧都没有 —— 有机磷必然带 P–O 键"
            f"（磷酸酯/膦酸酯），这个结构在天然界不存在"
        )
    elif n_p > 0 and n_o < n_p:
        notes.append(
            f"含 {n_p} 个磷但只有 {n_o} 个氧 —— 每个磷至少要配 2 个氧，氧明显不够"
        )

    # 磷：1-3 个都正常（磷酸酯、核苷酸、辅酶）。5 个以上才真罕见
    if n_p >= 5:
        notes.append(f"含 {n_p} 个磷，远超天然产物常见范围（多为 0~3 个）")

    # 硫：6 个以上基本只在特殊次级代谢物
    if n_s >= 6:
        notes.append(f"含 {n_s} 个硫，极罕见")

    # 碳太少而杂原子扎堆
    if c <= 5 and (n_p + n_s) >= 3:
        notes.append(f"只有 {c} 个碳却带 {n_p + n_s} 个 P/S，这个骨架不像天然分子")

    return "；".join(notes) if notes else None


def _assess_reliability(neutral, n_cand, has_iso, cands, observed_m1=None, observed_m2=None):
    """判断这次结果可信不可信。返回 (等级, 一句话解释)。

    ⚠️ 关键设计（2026-12-22 踩坑修正）
    -----------------------------------
    原来只看 `confidence`（softmax 归一化的**相对**值），这是错的。

    实例：m/z 217.0032 提出两个候选，实测 M+2=0.8%，
          而两个候选的理论 M+2 分别是 5.9% 和 15.3% —— 都差了 7 倍以上！
          但 softmax 只问"谁更差"，结果给较好的那个 100% 置信度，
          然后可信度判定说 HIGH。**这是胡说。**

    **相对置信度必须配合绝对拟合检验。** 如果 Top1 的理论同位素
    和实测值对不上，那不管它排第几，都得判低可信度。
    """
    if has_iso:
        top = cands[0] if cands else None
        if top is None:
            return "low", "没有候选"

        top_conf = top["confidence"]

        # ---- 绝对拟合检验：Top1 的理论同位素跟实测对得上吗 ----
        theo = top.get("iso_theory") or {}
        misfits = []
        if observed_m1 is not None and theo.get("M+1"):
            ratio1 = observed_m1 / theo["M+1"]
            if not (0.6 <= ratio1 <= 1.7):
                misfits.append(
                    f"实测 M+1 {observed_m1:.1f}% 只有理论 {theo['M+1']:.1f}% 的 "
                    f"{ratio1:.2f} 倍"
                )
        if observed_m2 is not None and theo.get("M+2"):
            ratio2 = observed_m2 / theo["M+2"]
            if not (0.35 <= ratio2 <= 2.8):
                misfits.append(
                    f"实测 M+2 {observed_m2:.1f}% 只有理论 {theo['M+2']:.1f}% 的 "
                    f"{ratio2:.2f} 倍"
                )

        if misfits:
            return "low", (
                "候选式都与同位素实测对不上：" + "；".join(misfits)
                + "。这说明【没有正确的候选】，很可能加合物选错了，"
                "或者这个峰不是单分子离子（源内碎裂/共流出/多聚体）"
            )

        # ⚠️ 措辞统一成「相对领先」（2026-12-24）
        # 表格列头、结论卡副标题都已经改口叫「相对领先」，
        # 这里再说「置信度 100%」会让同一屏出现两种口径。
        # 而且 100% 这个数字本身就在误导：它只说明「第二名差得远」，
        # 不说明「这个答案对」。
        if top_conf > 0.8:
            return "high", (
                f"有同位素约束，Top1 相对领先 {top_conf*100:.0f}%，同位素形状吻合"
            )
        if top_conf > 0.5:
            return "medium", (
                f"有同位素约束，Top1 相对领先 {top_conf*100:.0f}%，建议结合二级谱确认"
            )
        return "low", (
            f"有同位素但候选之间拉不开，Top1 仅相对领先 {top_conf*100:.0f}%"
        )

    # 没同位素
    if n_cand == 1:
        return "high", "只有一个候选式符合化学规则，可以采信"
    if neutral <= MASS_RELIABLE_NO_ISOTOPE and n_cand <= 3:
        return "medium", f"{n_cand} 个候选式，质量小、区分度高，排第一的很可能对"
    if n_cand <= 8:
        return "low", f"{n_cand} 个候选式，仅凭质量无法区分，需要同位素或二级谱"
    return "low", f"{n_cand} 个候选式，仅凭质量已无法判断，必须补证据"


def _adduct_alternatives(mz, pol, current, ppm):
    """列出其他加合物假设下会推出什么，让用户知道选错加合物的后果。"""
    out = []
    for ad, desc in ADDUCT_CHOICES[pol]:
        if ad == current:
            continue
        try:
            n = core.neutral_mass(mz, ad)
        except Exception:
            continue
        if n < 50 or n > 1200:
            continue
        c = core.enumerate_formulas(n, ppm=ppm)
        out.append({
            "adduct": ad,
            "description": desc,
            "neutral_mass": n,
            "n_candidates": len(c),
            "top_formula": c[0]["formula"] if c else None,
        })
    return out


def solve_from_file(
    mz: float,
    file_path: str,
    polarity: str = "POS",
    adduct: str | None = None,
    ppm: float = 5.0,
    tol_da: float | None = None,
    min_rel_intensity: float = 0.2,
    use_ms2: bool = True,
    ms2_ppm: float = 5.0,
    ms2_top_k: int = 12,
    ms2_rt_window: float = 0.3,
) -> dict:
    """主力路径：给 m/z + 一个 .raw/.mzXML，自动提同位素 + MS2 再推分子式。

    🚨 找母离子的容差默认跟 ppm 走，不再写死 0.02 Da（2026-12-28）
    ------------------------------------------------------------------
    原来是 `tol_da=0.02`，绝对容差。在 760 Da 处这等于 **26 ppm** ——
    比用户设的 5 ppm 宽 5 倍多。后果是：用户填一个数据里并不存在的 m/z，
    程序会默默去找「附近的峰」，把 7 ppm 外的别的东西当成母离子，
    然后一本正经地给出一整套同位素和评分。

    这不是假设。实测过：`m/z 760.5851` 在 QC-1_POS 里根本没有这个峰，
    最近的是 760.5797（差 7.2 ppm）。旧代码照样出结果，用户完全看不出
    自己查的峰不存在。

    对高分辨数据来说这尤其危险 —— 4 位小数的意义就是「我知道我在看哪个峰」，
    拿 26 ppm 的窗口去兜，等于把这个前提废掉了。

    现在的规则：
      · tol_da=None（默认）→ 用 `mz * ppm * 1e-6` 算，跟用户设的容差一致
      · 显式传 tol_da  → 用传进来的值（低分辨数据可以显式放宽）
      · 找不到 → 明确报「这份数据里没有这个峰」，降级为纯 m/z 推断，
                 并在警告里写清差了多少 ppm

    ⚠️ ms2_rt_window 的单位是**分钟**，默认 0.3 分钟（18 秒）
    ------------------------------------------------------
    原来写 60.0，本意是 60 秒，但内部 RT 单位是分钟（pyteomics 读 mzXML
    会把 retentionTime="PT238.597S" 自动折算成 3.9766 分钟）。
    所以 60.0 实际是 **60 分钟** —— 比整条色谱（12 分钟）还长，
    等于完全没限制，MS2 可以挂到任意时间的谱上。

    **教训：带单位的参数，单位和默认值必须写在名字里或注释里，
    不能靠「记得」。**

    与 solve() 的区别：用户不用自己填 M+1/M+2，程序去文件里找。

    ⚠️ min_rel_intensity 默认 0.2 而不是 1.0（2026-12-22 踩坑）
    -----------------------------------------------------------------
    原来设 1.0，结果 m/z 217.0032 的 M+2 实测只有 0.81%，被这条阈值砍掉了。
    `check_isotope_shape()` 拿不到 M+2，只能判"无法解释"，误判为假簇。
    而真实情况：这是 6 个氧的化合物，18O 贡献 1.23% 本该在 M+2 上。

    **教训：提取阈值（宁可多收，让判别层去筛）不应该和判别门槛共用一个数。**
    提取阶段要宽松 —— 多收一个噪声的代价，远小于漏掉一个真信号的代价。
    """
    import isotopes
    import spectra

    # 默认容差跟 ppm 走（2026-12-28）
    if tol_da is None:
        tol_da = mz * ppm * 1e-6

    try:
        spec = spectra.find_mz_spectrum(file_path, mz, tol_da=tol_da)
    except spectra.SpectrumUnavailableError as e:
        # 文件读不了不该让整个分析失败 —— 降级成纯 m/z 模式，并说清楚
        res = solve(mz, polarity, adduct=adduct, ppm=ppm)
        res.setdefault("warnings", []).insert(
            0, f"文件读不出来（{e}），已降级为只用 m/z 推断，结果可信度降低。"
        )
        res["file_error"] = str(e)
        return res

    if spec is None:
        res = solve(mz, polarity, adduct=adduct, ppm=ppm)
        res.setdefault("warnings", []).insert(
            0,
            f"这份数据里没有 m/z {mz:.4f} ±{tol_da:.4f} Da"
            f"（±{ppm} ppm）的峰。可能这个峰不在这份数据里，或者 m/z 填错了。"
            f"已降级为只用 m/z 推断，结果可信度降低。"
            f"如果确认是这个峰但质量偏差较大，可以把容差调大再试。"
        )
        return res

    # ⚠️ 同位素的搜索窗口不能跟母离子容差共用（2026-12-28）
    # ------------------------------------------------------
    # 一开始我把两者都设成 `mz*ppm*1e-6`，结果 317.0564 的 M+2 抓不到了：
    #   宽容差（0.02 Da）→ 同位素 M+1=10.98、M+2=1.77 都提到了
    #   ppm 容差（0.0016 Da）→ 只提到 M+1=10.98，M+2 漏掉
    # 于是 Top1 从 C10H14N4O4P2（理论 M+2=1.6，与实测 1.77 吻合）变成
    # C8H17N2O7PS（理论 M+2=6.8，与实测差很远）—— 反而更错。
    #
    # 原因：同位素峰的信噪比比母离子低得多。M+2 可能只有基峰的 1%，
    # 峰中心定位误差自然更大；而且 13C 的精确质量增量不是整数，
    # 窗口太窄会系统性漏掉。
    #
    # 所以分开：**找母离子按用户 ppm（严格），找同位素按固定 0.02 Da 下限
    # （宽松）**。这不是放宽标准 —— 母离子找错了整个结果都错，
    # 同位素窗口宽一点只是「多看几个候选峰」，后面 shape 判据会筛。
    iso_tol_da = max(tol_da, 0.02)
    iso = isotopes.group_isotopes(
        spec["peaks"], mz, mass_tol_da=iso_tol_da,
        min_rel_intensity=min_rel_intensity,
    )

    if "error" in iso:
        res = solve(mz, polarity, adduct=adduct, ppm=ppm)
        res.setdefault("warnings", []).insert(
            0, f"找到谱了但提不出同位素簇（{iso['error']}），已降级为只用 m/z 推断。"
        )
        return res

    res = solve(
        mz, polarity, adduct=adduct, ppm=ppm,
        observed_m1=iso["ratios"].get("M+1"),
        observed_m2=iso["ratios"].get("M+2"),
    )

    # 把谱图侧的信息挂上去，界面可以显示「依据是什么」
    res["spectrum"] = {
        "scan": spec["scan"],
        "rt": spec["rt"],
        "n_peaks": len(spec["peaks"]),
        "peak_intensity": spec["peak_intensity"],
    }
    res["isotope"] = {
        "charge": iso["charge"],
        "quality": iso["quality"],
        "seed_rel_to_base": iso["seed_rel_to_base"],
        "isotopes": iso["isotopes"],
        "shape_ok": iso["shape"]["ok"],
        "shape_reasons": iso["shape"].get("reasons", []),
    }

    # ---- MS2 ----
    ms2_found = False
    if use_ms2:
        ms2_found = _attach_ms2(res, file_path, mz, spec, polarity, adduct,
                                ppm=ppm, ms2_ppm=ms2_ppm, tol_da=tol_da,
                                top_k=ms2_top_k, rt_window=ms2_rt_window)
    if not ms2_found:
        res.setdefault("warnings", []).append(
            "没有可用的二级谱，结论只基于质量 + 同位素。"
            "如果能找到原始 MS2，判别力会明显提高。"
        )

    # ---- 母峰太弱的警告（2026-12-22 加）----
    # 母峰只占基峰 0.3% 说明这是个背景/噪声峰，不是真实化合物离子。
    # 这种情况下即使候选式、同位素、MS2 都对得上，结论也不能当真 ——
    # 820.6012 那次假簇就是这么来的。
    rel = iso["seed_rel_to_base"]
    if rel < 1.0:
        res["warnings"].insert(
            0,
            f"这个峰只占同谱基峰的 {rel:.2f}%，很可能不是真实化合物离子"
            f"（背景/噪声峰）。即使结论看起来自洽，也不要采信。"
        )
        if res["reliability"] in ("high", "medium"):
            res["reliability"] = "low"
            res["reliability_note"] = (
                f"目标峰仅占基峰 {rel:.2f}%，是弱峰/背景峰，结论不可采信"
            )

    # 同位素本身不可信时，必须告诉用户「这结论别当真」
    # 但如果 MS2 明确支持 Top1，那就不该一刀切判 low —— MS2 是独立证据
    if iso["quality"] == "poor":
        ms2 = res.get("ms2") or {}
        if ms2.get("strong"):
            res.setdefault("warnings", []).append(
                f"同位素簇质量差（{iso['quality']}），但二级谱明确支持 "
                f"{res['top_formula']}，结论仍可作为参考。"
            )
        else:
            res["warnings"].insert(
                0,
                f"同位素簇质量差（{iso['quality']}），"
                + ("；".join(iso["shape"].get("reasons", [])) or "簇不完整")
                + "。这次结果请当作参考，不要直接采信。",
            )
            res["reliability"] = "low"
            # ⚠️ 措辞从「不可信」改成「不能单独作依据」（2026-12-24）
            # ----------------------------------------------------
            # 原来写「同位素簇不可信，结论仅供参考」。但加了评分板之后，
            # 同一张卡上可能出现「62 分 / 中等」+「不可信」两句并排 ——
            # 分数说「还能用」，这句话说「不能用」，读者只会不知道该信哪个。
            #
            # 实际情况是：同位素这一项证据本身有问题（49 分就是这么来的），
            # 但质量项还是好的。所以准确的说法是「不能只靠它下结论」，
            # 不是「整个结论作废」。评分板已经把这个「部分可信」
            # 用 62 分表达出来了，note 只需说清是哪一项坏了。
            res["reliability_note"] = "同位素簇形状可疑，这一项不能当依据，需结合其他证据"

    return res


def _attach_ms2(res, file_path, mz, ms1_spec, polarity, adduct, ppm=5.0,
                ms2_ppm=5.0, tol_da=None, top_k=12, rt_window=0.3) -> bool:
    """找 MS2、打分、并把结果写回 res（原地修改）。

    Returns: 是否真的用上了 MS2（用于决定要不要提示「没有二级谱」）

    设计要点
    --------
    - 找不到 MS2 不是错误，只是少一份证据，res["ms2"] 会是 None
    - **必须用 MS1 的 RT 限定时间窗**（单位：分钟），否则可能拿到同分异构体的碎片
    - MS2 打完分后候选要重排，所以 top_formula/top_confidence 得跟着更新
    - `tol_da=None` 时按 `mz * ppm * 1e-6` 算，跟找母离子的容差保持一致
      （2026-12-28：原来写死 0.02 Da，760 Da 处等于 26 ppm，太宽）

    🚨 2026-12-22 下午新增：母离子物理一致性直查
    -------------------------------------------
    实测发现 m/z 132.1025 的 MS2（scan 3631）谱里有 134.1072 的碎片，
    **比母离子重 2 Da，物理上不可能**。真母离子是 134.1062。

    这里做两件事：
      1. `spectra.find_ms2` 已把「碎片比母离子重」的谱排除在正常挑选之外
      2. 若最终拿到的谱仍然 physical_ok=False，**不参与打分**，
         只作提示，避免用一个错母离子的谱去否定正确候选
    """
    import ms2 as ms2mod
    import spectra

    if tol_da is None:
        tol_da = mz * ms2_ppm * 1e-6

    try:
        spec2 = spectra.find_ms2(
            file_path, mz, tol_da=tol_da,
            rt=ms1_spec.get("rt"), rt_window=rt_window,
        )
    except spectra.SpectrumUnavailableError as e:
        res.setdefault("warnings", []).append(f"二级谱读取失败：{e}")
        res["ms2"] = None
        return False
    except Exception as e:
        res.setdefault("warnings", []).append(f"二级谱处理异常：{e}")
        res["ms2"] = None
        return False

    if spec2 is None:
        res["ms2"] = None
        res.setdefault("warnings", []).append(
            f"这份数据里没找到 m/z {mz:.4f}（±{tol_da} Da）的二级谱"
            f"（也可能有，但采集时间点离得太远，超出 ±{rt_window:g} 分钟窗口）。"
        )
        return False

    # ── 共隔离谱：隔离窗口里混了别的离子，这张谱不能用来判分子式 ──
    # 泰哥实测发现（2026-12-22）：同一个色谱峰上 6 张 MS2，母离子全标 132.1021，
    # 但只有 scan 3724/3812/3900 是干净的。3575 的 +1 峰 24.8%（C6 理论 7%）、
    # 3631 的 +2 峰 27.9%（C6 理论 0.6%）—— 都混了碳数更高的离子。
    #
    # 为什么不能「剔掉脏碎片继续用」：
    # 混进来的离子其碎片会大量「解释不了」正确候选，反而把对的否掉。
    # 宁可退到一张 RT 差 0.15 分钟的干净谱，也不用脏谱。
    if not spec2.get("physical_ok", True):
        q = spec2.get("quality") or {}
        why = "；".join(q.get("reasons") or []) or "谱里混进了别的离子"
        res["ms2"] = {
            "scan": spec2["scan"], "rt": spec2["rt"],
            "precursor_mz": spec2["precursor_mz"],
            "n_frags": 0, "fragments": [], "strong": False,
            "quality": q,
            "note": f"这张是共隔离谱（{why}），未参与打分",
        }
        res.setdefault("warnings", []).append(
            f"二级谱（scan {spec2['scan']}）是共隔离谱 —— {why}。"
            f"DDA 的隔离窗口里混进了别的母离子，它的碎片会误导判断，"
            f"所以没有采用。数据里没有更干净的谱。"
        )
        return False

    frags = ms2mod.pick_fragments(spec2["peaks"], spec2["precursor_mz"],
                                  top_k=top_k)
    if len(frags) < 4:
        res["ms2"] = {
            "scan": spec2["scan"], "rt": spec2["rt"],
            "n_frags": len(frags), "fragments": frags, "strong": False,
            "note": f"只挑出 {len(frags)} 个可用碎片，太少，未参与打分",
        }
        res.setdefault("warnings", []).append(
            f"二级谱（scan {spec2['scan']}）只有 {len(frags)} 个可用碎片，"
            f"不足以判断分子式。"
        )
        return False

    before = res["top_formula"]
    cands = res["candidates"]
    # 从 isotope 里取实测 M+1/M+2（isotopes 是列表，不是字典）
    ratios = {}
    for it in (res.get("isotope", {}).get("isotopes") or []):
        ratios[it.get("label")] = it.get("rel")
    cands = ms2mod.annotate_candidates(
        cands, frags, polarity=polarity, ppm=ms2_ppm,
        max_candidates=12, precursor_neutral=res["neutral_mass"],
        observed_m1=ratios.get("M+1"), observed_m2=ratios.get("M+2"),
    )
    res["candidates"] = cands

    top = cands[0] if cands else None
    new_top = top["formula"] if top else None
    top_ms2 = top.get("ms2") if top else None

    # MS2 把 Top1 换掉了 —— 这是最有价值的信息，必须显眼地告诉用户
    if new_top and before and new_top != before:
        old = next((c for c in cands if c["formula"] == before), None)
        old_enr = (old.get("ms2") or {}).get("enrichment") if old else None
        res["ms2_changed_top"] = {
            "from": before,
            "to": new_top,
            "old_enrichment": old_enr,
            "new_enrichment": (top_ms2 or {}).get("enrichment"),
        }

    res["top_formula"] = new_top
    res["top_confidence"] = top["confidence"] if top else 0.0

    strong = bool(top_ms2 and top_ms2.get("useful") and top_ms2["enrichment"] >= 0.5)
    res["ms2"] = {
        "scan": spec2["scan"],
        "rt": spec2["rt"],
        "precursor_mz": spec2["precursor_mz"],
        "n_frags": len(frags),
        "fragments": frags,
        # 原始峰表（未经提纯）—— 给界面画谱图用。
        # 提纯后的 fragments 只有 12 个，画出来不像一张谱；
        # raw_peaks 是完整的，用户看到的就是仪器采到的样子。
        "raw_peaks": list(spec2.get("peaks") or []),
        # 整张谱的每个峰 + 它的身份（碎片/母离子/同位素/共隔离/太弱）。
        # 2026-12-22 泰哥说「碎片列表里凭什么不能有母离子」——
        # 全列出来 + 说清角色，比删掉更可信。
        "peak_rows": ms2mod.classify_peaks(
            spec2.get("peaks") or [], spec2["precursor_mz"], top_k=top_k),
        "strong": strong,
        "quality": spec2.get("quality"),
        "top_enrichment": (top_ms2 or {}).get("enrichment"),
        "top_explain_rate": (top_ms2 or {}).get("explain_rate"),
        "top_null_rate": (top_ms2 or {}).get("null_rate"),
        "note": ms2mod.summarize(frags, top_ms2),
    }

    # MS2 定了局就提升可信度；说不清就别动原来的判定
    if strong:
        if top["ms2_tier"] == 0 and res["reliability"] in ("low", "medium"):
            res["reliability"] = "high"
            res["reliability_note"] = (
                f"二级谱明确支持 {new_top}：{res['ms2']['note']}"
            )
        elif top["ms2_tier"] == 0:
            res["reliability_note"] += f"；二级谱进一步支持：{res['ms2']['note']}"
    elif top and top["ms2_tier"] == 2:
        res.setdefault("warnings", []).append(
            f"排第一的 {new_top} 与二级谱明显对不上（{res['ms2']['note']}），"
            f"这个结论很可能不对。"
        )
        # 两条独立证据都说不对时，必须判 low 而不是 medium（2026-12-22）
        # 实测 m/z 217.1278：MS2 一个碎片都解释不了，候选式还含 2 个磷。
        # 单个证据可以「需要人工确认」，两个独立证据同向就该直接说「别信」。
        chem_bad = bool(_chemistry_caveat(top.get("comp") or {}))
        if chem_bad:
            res["reliability"] = "low"
            res["reliability_note"] = (
                "二级谱对不上，候选式化学上也可疑 —— 两条独立证据同向，"
                "这个峰很可能不是单分子离子"
            )
        elif res["reliability"] == "high":
            res["reliability"] = "medium"
            res["reliability_note"] = "质量+同位素支持，但二级谱对不上，需要人工确认"

    return True


def _fmt_conf(conf: float, is_top: bool = False) -> str:
    """置信度显示（2026-12-22 定稿）。

    ⚠️ 为什么不是「每个候选都给一个百分比」
    --------------------------------------
    实测 m/z 317.0564：score 从 -1.9 跨到 -288.8（同位素惩罚极陡）。
    任何 softmax 在这种跨度下都会把后面压成 1e-47% 这种数。
    试过科学计数法，显示成 `5e-37%` —— **数学上诚实，实用上没用**。

    真相是：**置信度是相对量，只有 Top1 的数值有意义。**
    「第 4 名 3e-37%」想说的其实是「第 4 名跟第 1 名差了天文数字」，
    而这个信息用**排名位置**已经表达完了。

    所以：Top1 给百分比（用户只需要知道「这个答案有多确定」），
    其余低于 0.1% 的直接留空 —— 排名本身就是答案。
    """
    pct = conf * 100
    if pct >= 0.1:
        return f"{pct:.1f}%"
    if is_top:
        return "<0.1%"
    return "—"


def rdbe_section_lines(cand: dict) -> list[str]:
    """把 Top1 的不饱和度摊开讲清楚（2026-12-23 泰哥定：能算的算到极致）。

    🚨 措辞红线（这条比排版重要）
    ---------------------------
    写「这个分子式**允许**什么」，绝不写「这个化合物**是**什么」。
    RDBE 是价键差额，它只知道「缺了 2N 个氢」，不知道缺在哪。
    C9H11NO3 的 RDBE=5，既可以拆成「1 苯环 + 1 羰基」（酪氨酸），
    也可以拆成「5 个孤立双键」—— 两者分子式、精确质量、同位素分布
    完全相同，MS1 分不开，MS2 也未必分得开。

    所以这个函数只输出三类东西：
      ① 计算过程（代值，让用户能自己复核）
      ② 全部合法拆分（数学事实，无穷举之外的筛选）
      ③ 必然成立的上界与否定（由分子式直接推出，无猜测成分）
    第 ③ 类里的「一定不含」尤其有用 —— 那是能真否掉结构的结论。

    分成两个函数是因为硬分割（`-` 线）比中文字符宽度好控制：
    报告是等宽字体，中文占 2 个英文字符位，靠 `f"{x:<14}"` 补位必错，
    所以小节内一律不做跨行对齐，只用「·」和缩进表达层级。
    """
    comp = cand.get("comp") or {}
    if not comp:
        return []
    b = core.rdbe_breakdown(comp)
    f = cand.get("formula", "?")
    d = b["rdbe"]
    t = b["terms"]

    out: list[str] = []
    out.append("")
    out.append(f"不饱和度（RDBE）—— {f}")
    out.append("-" * 66)

    # ── ① 怎么算出来的 ──
    # 把公式和代值分行写，用户可以逐行核对。这是「有理有据」的最低要求。
    #
    # ⚠️ 代值行别用 f-string 嵌套同类引号 —— 泰哥机器上是 Python 3.10，
    #    3.12 之前 f-string 里不能复用外层引号（语法直接报错）。
    #    这里改成先拼字符串再加进去，跨版本都能跑。
    c_, h_, x_, n_, p_ = t["C"], t["H"], t["halogen"], t["N"], t["P"]
    if n_ or p_:
        expr = "%d − (%d + %d)/2 + (%d + %d)/2 + 1" % (c_, h_, x_, n_, p_)
    else:
        expr = "%d − (%d + %d)/2 + 1" % (c_, h_, x_)
    out.append("  算法：RDBE = C − (H + 卤素)/2 + (N + P)/2 + 1")
    out.append("  代值：" + expr + " = " + ("%g" % d))
    # 🚨 元素处理的隐含假设必须写明（2026-12-23）
    # ------------------------------------------
    # 这条公式里三个「看不见的决定」，用户拿计算器复核时一定会撞上：
    #   · 卤素按一价计入分子式（-X 相当于一个 H）—— 这个符合直觉
    #   · P 按**五价**计（+0.5/个）—— 生物分子里的磷几乎全是磷酸酯，
    #     不这么算磷脂的 RDBE 会变成 x.5，被判「非整数」直接扔掉
    #   · S **不计 0** —— 这是通行做法（Seven Golden Rules、HR2 都这么干），
    #     但硫酸酯/磺酸里的 S 是六价，S=O 双键没有一致的 RDBE 算法
    # 不写出来，用户含硫的式子自己一算对不上，就会以为软件算错了。
    _notes = []
    if t["S"]:
        _notes.append("S 计 0（硫酸酯/磺酸的 S=O 没有一致的 RDBE 算法，"
                      "主流软件都按 0 处理）")
    if t["halogen"]:
        _notes.append("卤素按一价计入，视同氢")
    if t["P"]:
        _notes.append("P 按五价计（每个 +0.5），磷酸酯/磷脂就是这种情况")
    if _notes:
        out.append("")
        for nt in _notes:
            out.append("  注：" + nt)
    out.append("")
    # 「少 0 个氢」读着像病句，r=0 单独说 —— 完全饱和本身就是信息
    if d == 0:
        out.append("  含义：氢数正好是饱和烷烃的量，即完全没有不饱和度和环")
    else:
        out.append(f"  含义：比同碳数的饱和烷烃少 {int(round(d * 2))} 个氢，"
                   f"即 {d:g} 个不饱和度")
        out.append("        （每缺 2 个氢算 1 个；一个环或一个双键各算 1）")

    # 🚨 这里的条件是 d < 0，不是 d <= 0（2026-12-23 实测己烷时发现）
    # ------------------------------------------------------------------
    # 第一版写 `d <= 0`，于是 RDBE=0 的己烷、乙醇、四氯化碳
    # 全被报成「RDBE 不是非负整数，中性分子不成立」——
    # **0 是完全合法的**，它表示完全饱和（烷烃、醇、醚、饱和脂肪酸）。
    # 而 RDBE=0 恰恰是最常见的一类分子，这个 bug 会把它们全判死。
    if not b["integer"] or d < 0:
        out.append("")
        if d < 0:
            out.append("  ⚠ RDBE 为负数 —— 这个式子连基本价键都不满足，"
                       "不可能存在")
        else:
            out.append("  ⚠ RDBE 不是整数 —— 含奇数个 N/P 的自由离子才会这样，"
                       "中性分子不成立")
        return out

    r = int(round(d))
    splits = b["splits"]

    # ── ② 全部合法拆分 ──
    # 不做「化学上像不像」的过滤：这一节的价值就是完整摊开数学允许的范围。
    # 超过 12 种只列前 12 种（按三键少、环少优先），否则报告会被这一节占满。
    out.append("")
    if r == 0:
        # RDBE=0 只有一种可能，列「共 1 种」比列「共 0 种」自然
        # （splits 里其实有 1 条 ring0/db0/tb0，但读起来是废话）
        out.append("  0 个当量 —— 完全饱和：无环、无双键、无三键")
        out.append("        饱和烷烃 / 饱和醇 / 饱和醚 / 饱和脂肪酸都是这一类")
        show_n = 0
    else:
        out.append(f"  这 {r} 个当量怎么分配（数学上全部合法，共 {len(splits)} 种）：")
        show_n = 12
    for sp in splits[:show_n]:
        bits = []
        if sp["ring"]:
            bits.append(f"环 {sp['ring']}")
        if sp["double"]:
            bits.append(f"双键 {sp['double']}")
        if sp["triple"]:
            bits.append(f"三键 {sp['triple']}")
        if not bits:
            bits.append("全饱和（无环无双键）")
        out.append("      " + "  ·  ".join(bits))
    # ⚠️ 只有真的开始列了才说「还有 N 种」（r==0 时 show_n=0，会误报「还有 1 种」）
    if show_n and len(splits) > show_n:
        out.append(f"      …还有 {len(splits) - show_n} 种（三键少的、环少的在前）")

    # ── ③ 必然成立的结论 ──
    # 这一段全是硬结论：不是「可能」，是「一定」或者「一定不」。
    out.append("")
    out.append("  由分子式必然推出（这部分没有猜测成分）：")
    if r == 0:
        # RDBE=0 时三条上界全是 0，逐条列出来只是刷屏。
        # 一句说清反而更有力 —— 这是**唯一**能完全排除到结构层面的情况：
        # 全部候选里不存在任何环和任何不饱和键，这是真结论，不是上界。
        out.append("      无环、无双键、无三键 —— 全饱和直链或支链")
        out.append("      （这类分子式不需要看拆分，结构上已经限定死了）")
        # 含氧的饱和小分子（乙醇、甘油、糖醇）也是 RDBE=0 的大户，
        # 只否定不肯定会让读者以为「查不到酯/醚类」。
        if t["O"]:
            out.append(f"      O {t['O']} 个全部是单键氧：醇羟基 / 醚 / 过氧")
            out.append("      （一定不是羰基、羧基、酯、内酯 —— 那些都要占当量）")
        out.extend(_rdbe_caveat_lines())
        return out

    out.append(f"      环数 ≤ {b['max_ring']}"
               + (f"    （受限于当量总数：{b['max_ring']} 个环就把全部当量用完了）"
                  if b["max_ring"] == r else
                  f"    （最小 3 元环也要占 3 个重原子，本式共 {b['heavy']} 个）"))
    if b["max_benzene"]:
        out.append(f"      苯环 ≤ {b['max_benzene']}"
                   f"    （一个苯环要 6 个 C、占 4 个当量，本式 C {t['C']} 个）")
    else:
        out.append("      苯环 ≤ 0    ← 一定不含苯环（C 数或当量不够凑一个苯环）")
    if b["max_tb"]:
        out.append(f"      三键 ≤ {b['max_tb']}"
                   f"    （每个占 2 个当量，且需 2 个 C/N）")
    else:
        out.append("      三键 ≤ 0    ← 一定不含炔键/腈基")

    # 🚨 「环数 ≤ N」这条在 N 接近上界时要提醒一句（2026-12-23）
    # ------------------------------------------------------
    # C9H11NO3 的环数上界算出来是 4（13 个重原子 / 3），但酪氨酸只有 1 个环。
    # 用户看到「环 ≤ 4」很容易读成「可能四环」—— 那是把**必要条件**
    # 当成了**可能范围**。所以这里明说这条判据松在哪。
    #
    # ⚠️ 只在「当量数比重原子数更松」时才提示。
    #    第一版没加 `max_ring < r` 这个条件，棕榈酸 C16H32O2 就出现了
    #    自相矛盾的一段：上面写「受限于当量总数：1 个环就把当量用完了」，
    #    下面又写「这条很松」—— 同一件事两种说法，读者只会更困惑。
    if b["max_ring"] < r and b["max_ring"] > r // 2:
        out.append(f"      ↑ 环数这一条很松（只是「重原子够不够撑起来」的必要条件），")
        out.append(f"        化学上 RDBE={r:g} 的分子极少超过 {max(1, r // 2)} 个环。")

    # 能直接否掉的，单独点出来 —— 这是这一节最有实际价值的输出
    # ⚠️ 措辞：标题已经写了「可以直接排除」，条目里就不能再带「不」，
    #    否则「排除」+「不含」是双重否定，读起来要先绕一圈才懂。
    #    第一版写成「✗ 不含三键」，实测读着别扭，改成肯定式。
    #
    # ⚠️ r==0 的情况在上面就 return 了，这里不用再判 ——
    #    原来留了两条 `if b["max_ring"] == 0` / `if r == 0`，
    #    在 r==0 分支提前返回之后全成了死代码。
    negs = []
    if b["max_ring"] == 0:
        negs.append("任何环都不存在 —— 只能是开链化合物")
    if b["max_benzene"] == 0:
        negs.append("芳香环 —— 当量或碳数凑不出一个苯环")
    if b["max_tb"] == 0:
        negs.append("三键 —— 炔键、腈基这类都不成立")
    if t["O"] == 0:
        negs.append("羰基/羟基/醚 —— 一个氧都没有")
    if negs:
        out.append("")
        out.append("  可以直接排除：")
        for ng in negs:
            out.append(f"      ✗ {ng}")

    # ── ③b 含苯环的条件推理 ──
    # 🚨 这一段是「如果…那么…」，不是「它含有…」（2026-12-23）
    # ------------------------------------------------------
    # 一个苯环锁掉 4 个当量和 6 个碳，这是化学硬约束。所以只要假设
    # 「含 1 个苯环」，剩下的当量数就是**唯一确定**的，可以精确列举。
    # 对工程师来说这比看 11 种无约束拆分有用得多 —— 因为他往往已经
    # 从保留时间/离子源行为猜到大概有没有芳香环了。
    #
    # 措辞必须写成条件句。写「它含 1 个羰基」就是编。
    if b["max_benzene"] >= 1 and r >= 4:
        rest = r - 4
        out.append("")
        out.append(f"  若确实含 1 个苯环（锁掉 4 个当量、6 个碳），"
                   f"剩下 {rest} 个当量只能是：")
        if rest == 0:
            out.append("      （没有剩余的）—— 纯苯环，别无他物")
        else:
            for ring in range(0, min(rest, b["max_ring"] - 1) + 1):
                db = rest - ring
                if ring == 0:
                    out.append(f"      双键 {db}，无其他环")
                elif db == 0:
                    out.append(f"      再加 {ring} 个环，无其他双键（双环/三环体系）")
                else:
                    out.append(f"      再加 {ring} 个环  ·  双键 {db}")
        # 🚨 这句提示只在剩余当量 = 1 时说（2026-12-23 实测 ATP 时发现）
        # ------------------------------------------------------------
        # 第一版无条件说「最常见的是双键 1」，但 ATP（RDBE=7）剩余 3 个当量，
        # 它根本没有「双键 1」这一档 —— 报告里就在下一行自相矛盾了。
        # 条件化之后，「双键 1」这个说法只在真的只有 1 个当量时才出现。
        if rest == 1:
            out.append("      ↑ 最常见的两种：苯环 + 1 个羰基（苯甲酸、酪氨酸、")
            out.append("        苯丙氨酸这类）或苯环 + 1 个烯键（肉桂酸类）")
        elif rest == 3:
            out.append("      ↑ 天然产物里 3 个剩余当量常见于「苯环 + 2 个羰基 +")
            out.append("        1 个环」，如芳香族内酯、黄酮骨架的一部分")

    # ── ④ 红线声明 ──
    out.extend(_rdbe_caveat_lines())
    return out


def _rdbe_caveat_lines() -> list[str]:
    """「这不是结构结论」那段声明。抽出来是因为 RDBE=0 的分支也要用。

    🚨 这段文字是这个功能的安全带（2026-12-23 泰哥定的红线）
    -----------------------------------------------
    泰哥说要「把能算的算到极致展示出来」，但算出来的东西越具体，
    越容易被读成结构鉴定结论。所以每次输出拆解，后面必须跟这一段：

      · 质谱分不开同分异构体 —— 同一分子式下不同拆分方式的
        精确质量、同位素分布完全一样，MS1 根本没有区分能力；
      · 上面列的是「允许什么」不是「是什么」；
      · 定结构要靠 MS2、标品、NMR。

    措辞里避免「建议」「推测」这类软化词 —— 不是说「我们猜不准」，
    是说「这个信息在物理上就不存在」。两者的区别很重要。
    """
    return [
        "",
        "  ⚠ 质谱无法区分同分异构体。上面说的是「这个分子式允许什么」，",
        "    不是「这个化合物是什么」—— 同一个分子式下，不同拆分方式的",
        "    精确质量、同位素分布完全一样，MS1 根本分不开。",
        "    要定结构得靠 MS2 特征碎片、标品共流出或 NMR。",
    ]


def grade_result(res: dict) -> dict:
    """把「高/中/低可信」换成看得懂的分数和星级（2026-12-23 泰哥要求）。

    🚨 这不是给「哪个候选更对」排序，是给「这次结果值不值得信」打分
    ==========================================================
    区别很关键：候选之间的排序已经由 core.score_candidates 的
    对数似然做完了（那是**相对**比较）。这里要做的是**绝对**评价 ——
    哪怕 Top1 排第一，也可能整体证据很差（20 个候选、同位素对不上）。
    原来的「高可信」三个字说不清差在哪，所以要拆开。

    ── 三项分数（2026-12-24 泰哥要求删掉「区分度」）──────────────
      m/z 吻合   **按绝对 ppm 分档**，与用户设的容差无关。
                 泰哥给的实测经验值：
                   0–5 ppm → 90–100     5–10 ppm → 80–90
                  10–15 ppm → 75–80     15–20 ppm → 70–75
                  20–25 ppm → 60–70     25–30 ppm → 50–60
                  >30 ppm → 不予考虑（判 0）
                 详见 _MZ_BANDS / _mz_fit_score。
      同位素吻合 M+1/M+2 的实测 vs 理论。这一项最容易翻车，也最有判别力。
      二级谱吻合 碎片解释率超出随机水平的量（enrichment）。

    三项全都是「实测数据 vs 计算值」的比对，同一个维度，可以直接平均。

    🚨 为什么删掉了「区分度」（泰哥原话：「没道理」）──────────────
    区分度是 Top1 的 confidence，即**同一批候选内部**的归一化权重。
    它衡量「第一名领先第二名多少」，但**领先多少不等于答案对不对**。
    更关键的是：候选数量由用户的 ppm 容差决定 —— 容差放宽，候选变多，
    区分度自动下降。那样同一个数据会因为「用户手一松」被二次惩罚
    （第一次在 m/z 项扣分，第二次在这里打折）。这不合理。

    要表达「有 20 个候选」这件事，结论卡上直接写候选数就行，
    不必折成一个看起来像分数、其实是相对值的百分比。

    ── 总分：短板优先，不用平均（为什么）────────────────────
    ⚠️ 这里的原始反例用的是 m/z 760.5851，后来查明那个 m/z 在数据里
    并不存在（它是 PC 34:1 的理论值，实测峰是 760.5797，差 7.1 ppm）。
    下面的数字仅作当时的推导记录，可复现的反例换成 768.5390：
      质量 99、同位素 40、二级谱 0  →  平均法 46.3（三星），短板法 23（一星）
    平均法的问题：一项优秀能掩盖一项崩掉。而证据链是**短板决定**的 ——
    同位素对不上，质量再准也没用（那是同分异构，物理上分不开）。

    所以：拟合分 = 0.5×最低分 + 0.5×平均分。既看短板又不至于一票否决。

    ── 缺数据要封顶（第二组实测反例）───────────────────────
      m/z 798.54  同位素完全提不出来 → 只剩 m/z 一项
    如果只算「有的那些」，它会拿 m/z 的 98 分。**没测到不等于合格。**
    所以：只有 1 项数据封顶 60，只有 2 项封顶 84。宁可给低，
    也不能让「缺证据」变成「满分」。

    ⚠️ 封顶只在**真的压下来**时才说（2026-12-24）
    如果原始分本来就低于天花板（比如只有两项证据但只得 62 分），
    就不该附「最高 84 分」那句话 —— 否则用户会以为 62 分是被封顶的
    结果，从而忽略真正的短板（同位素只拿 49）。
    """
    cs = res.get("candidates") or []
    if not cs:
        return {"available": False}
    top = cs[0]

    # ⚠️ 这里刻意**不读** res["query"]["ppm"]（2026-12-24）
    # m/z 分数按绝对 ppm 分档，跟用户设的容差无关 —— 所以不需要这个值。
    # 留着变量不用会让下一个改这个函数的人以为「容差还参与计算」。
    iso = res.get("isotope") or {}
    obs = {d.get("label"): d.get("rel") for d in (iso.get("isotopes") or [])}
    theo = top.get("iso_theory") or {}
    m2 = top.get("ms2") or {}

    # ---- ① m/z 吻合 ----
    # 🚨 改成绝对 ppm 分档，不再按容差比例（2026-12-24 泰哥定）
    # ------------------------------------------------------
    # 旧公式 `100 × (1 - |ppm| / 容差)` 有两个硬伤，泰哥一眼看出来了：
    #
    # ① **分数随用户的容差设置漂移。** 同一个 3.0 ppm 的候选，
    #    容差设 3 时拿 0 分（判死），容差设 20 时拿 85 分（优秀）。
    #    但质量偏差是数据本身的属性，跟用户怎么填容差无关 ——
    #    换个容差设置，同一份数据不该变成另一个人。
    #
    # ② **1 ppm 和 3 ppm 被拉得太开。** 旧公式在容差 5 下给 80 和 40，
    #    差 40 分。但两者都是「高分辨质谱上完全合格」的偏差，
    #    差这么多没有化学依据 —— 泰哥原话「1ppm 和 3ppm 区别没那么大」。
    #
    # 新规则：**绝对 ppm 分档**（分档表见 _MZ_BANDS，值由泰哥按实测经验给出）。
    # 关键特征：5 ppm 处是个**台阶**（90 → 85），不是连续斜坡。
    #   · 0–5 ppm 同属「合格」档，1 ppm(98) 和 3 ppm(94) 只差 4 分；
    #   · 跨过 5 ppm 立刻掉一档，7 ppm 只有 83 分 —— 明显次一等。
    #
    # 泰哥的描述精确对应这个设计：
    #   「阈值 5 时有 2 个备选，阈值 10 时 4 个 —— 多出来的 2 个
    #     在 5–10 ppm 之间，分数应该比前两个低一些」
    #   2.3 ppm → 95 分，7.1 ppm → 83 分，差 12 分，确实「低一些」，
    #   但没到「判死」，因为它们仍在用户放宽后的可接受范围内。
    s_mz = _mz_fit_score(abs(top.get("ppm", 0.0)))

    # ---- ② 同位素吻合 ----
    # ⚠️ 必须把 shape 判据的结论一起传进去（2026-12-28）
    # ------------------------------------------------
    # 原来只传 obs / theo 两个字典，于是「M+1、M+2 数字对得上」就满分，
    # 完全不管 check_isotope_shape 已经判这簇是假的。实测 768.5390 出现
    # 了自相矛盾的一幕：
    #   评分板：同位素吻合 95 分，M+1 / M+2 都与理论吻合
    #   警告条：M+3 该有 2.28% 却完全没找到，这不是真同位素簇
    # 两句话不可能同时成立 —— 簇既然是假的，「M+1/M+2 吻合」就只是
    # 三个不相干的峰碰巧落在该在的位置上。
    s_iso, iso_note = _iso_fit_score(
        obs, theo,
        shape_ok=iso.get("shape_ok"),
        shape_reasons=iso.get("shape_reasons") or [],
    )

    # ---- ③ 二级谱吻合 ----
    if m2.get("n_frags", 0) >= 4 and m2.get("useful", True):
        s_ms2 = 100.0 * float(m2.get("enrichment") or 0.0)
        ms2_note = (f"{m2.get('n_explained', 0)}/{m2.get('n_frags', 0)} 个碎片"
                    f"（随机可解释 {100*(m2.get('null_rate') or 0):.0f}%）")
    elif m2.get("n_frags", 0):
        s_ms2 = None
        ms2_note = f"碎片太少或判据失效（{m2.get('n_frags', 0)} 个）"
    else:
        s_ms2 = None
        ms2_note = "没有二级谱"

    # ---- 拟合分：短板优先 ----
    fits = [v for v in (s_mz, s_iso, s_ms2) if v is not None]
    n_fit = len(fits)
    fit_avg = sum(fits) / n_fit
    fit_min = min(fits)
    fit_raw = 0.5 * fit_min + 0.5 * fit_avg
    fit_score = fit_raw

    # ⚠️ cap_note 只在**封顶真的压下来**时才写（2026-12-24 实测发现）
    # ----------------------------------------------------------
    # 原来只要 n_fit==2 就无条件写「最高 84 分」。
    # 反例：m/z 768.5390 只有 m/z + 同位素两项有分时，原始分可能远低于 84，
    # 根本没被压 —— 却照样附一句「只有两种证据，最高 84 分（四星）」。
    # 用户读到会以为「这个低分是被封顶的结果」，把真实的短板盖住了。
    # 只有 raw > cap 时才说明「你这分本来更高，我压下来了」。
    cap_note = ""
    if n_fit == 1 and fit_raw > 60.0:
        fit_score = 60.0
        cap_note = "只有一种证据，最高 60 分"
    elif n_fit == 2 and fit_raw > 84.0:
        # ⚠️ 封 84 而不是 85（2026-12-24 取消区分度后暴露出来）
        # ----------------------------------------------------
        # 五星门槛是 ≥85。原来封 85，正好压线 —— 于是「只有两项证据」
        # 的结果能拿满星。实测 m/z 496.3398 就是 85 分 ★★★★★。
        # 但这违反「缺数据要保守」的原则：少一种证据不该和三种齐备同星。
        # 封 84 让它最高只能到四星。
        fit_score = 84.0
        cap_note = "只有两种证据，最高 84 分（四星）"

    total = fit_score

    stars = 5 if total >= 85 else 4 if total >= 70 else 3 if total >= 50 \
        else 2 if total >= 30 else 1

    return {
        "available": True,
        "mz_score": round(s_mz),
        "iso_score": None if s_iso is None else round(s_iso),
        "ms2_score": None if s_ms2 is None else round(s_ms2),
        "fit_score": round(fit_score),
        "total": round(total),
        "stars": stars,
        "n_fit": n_fit,
        "cap_note": cap_note,
        "iso_note": iso_note,
        "ms2_note": ms2_note,
        "n_candidates": res.get("n_candidates_total", len(cs)),
    }


# 绝对强度低于这个百分比，视为「没测到」而不是「测得不准」（2026-12-23）
ISOTOPE_NOISE_PCT = 0.5


# 质量偏差的硬上界（ppm）。超过这个值不再当候选考虑（2026-12-24 泰哥要求）
# 与界面上「±ppm」下拉框的最高档位保持一致，改一处必须改另一处。
MAX_PPM = 30.0


# 质量偏差分档表：（下限含, 上限含, 该档起点分数, 该档终点分数）
#
# 🚨 这是泰哥给的实测经验值（2026-12-24 定稿），不是拍脑袋定的
# ---------------------------------------------------
# 原话：「0-5 可以 90-100，5-10 可以 80-90，
#        10-15 可以 75-80，15-20 可以 70-75，20-25 可以 60-70，
#        25-30 可以 50-60。再高的 PPM 就不考虑了」
#
# ⚠️ 相邻档的端点首尾相接，全程**没有跳变**
# --------------------------------------------------
# 上一版第二档写的是 80–85，于是 5 ppm 处有个台阶（90 → 85）。
# 泰哥把第二档起点改成 90 之后变成 90 → 90，整条曲线连续了：
# 4.9 ppm=90.2、5.0 ppm=90、5.1 ppm=89.8。
#
# 这个改动是**对的**：质量偏差是连续物理量，仪器不会在 4.99 和 5.01
# 之间改变性质。「5–10 的候选要比 0–5 的低」这件事仍然成立，只是
# 从**悬崖**变成了**渐进**：5 ppm=90、7 ppm=86、10 ppm=80。
#
# 每档跨度都是 5 ppm，掉的分数：
#   0–5   掉 10 分（100→90）   常规合格区，正常波动
#   5–10  掉 10 分（90→80）    放宽后才纳进来的一档
#  10–15  掉  5 分（80→75）    已经很勉强
#  15–20  掉  5 分（75→70）
#  20–25  掉 10 分（70→60）    掉得明显，只作参考
#  25–30  掉 10 分（60→50）    **最后一档**，30 ppm 是硬边界
#
# ⚠️ 30 ppm 之外不再分档，直接判 0（见 _mz_fit_score 的收口逻辑）。
# 这不是「分很低」，是「不予考虑」——界面上 ±ppm 下拉也最高只到 30，
# 两处口径必须一致。
#
# 做成数据表而不是 if-else 链，是为了以后能改数字 —— 泰哥的经验值可能
# 随仪器换代变化，改这张表就行，不用碰逻辑。
_MZ_BANDS = [
    (0.0, 5.0, 100.0, 90.0),
    (5.0, 10.0, 90.0, 80.0),
    (10.0, 15.0, 80.0, 75.0),
    (15.0, 20.0, 75.0, 70.0),
    (20.0, 25.0, 70.0, 60.0),
    (25.0, 30.0, 60.0, 50.0),
]


def _mz_fit_score(ppm_abs: float) -> float:
    """质量偏差 → 分数。**绝对 ppm 分档，与用户设的容差无关。**

    🚨 为什么不能用「偏差占容差的比例」（2026-12-24 泰哥指正）
    ====================================================
    旧公式 `100 × (1 - |ppm| / 容差)` 是把这个分数当「窗口内的位置」，
    但质量偏差是**数据本身的物理属性**，不该随用户怎么填容差而变。
    实测对照（同一个 3.0 ppm 的候选）：

        用户容差 3   →  0 分（判死）
        用户容差 5   →  40 分
        用户容差 20  →  85 分（优秀）

    换个容差设置，同一份数据变成另一个人。这显然不对。

    而且泰哥指出「1 ppm 和 3 ppm 区别没那么大」—— 在容差 5 下旧公式
    给 80 和 40 分，差 40 分。可这两个都是高分辨质谱上完全合格的偏差，
    差这么多没有任何化学依据。

    ── 现在的分档 ────────────────────────────────────────
    直接用泰哥给的实测经验值（见 _MZ_BANDS 上方注释）：

        0–5 ppm   100 → 90    常规合格区
        5–10 ppm   90 → 80    放宽后才进来的一档
       10–15 ppm   80 → 75
       15–20 ppm   75 → 70
       20–25 ppm   70 → 60    掉得明显，只作参考
       25–30 ppm   60 → 50    最后一档，勉强能看一眼
        >30 ppm    0          不予考虑（不是「分低」，是「不算候选」）

    档内线性插值，档间首尾相接（全程无跳变）。
    """
    p = abs(ppm_abs)

    # ⚠️ 超过 30 ppm 直接 0，不走分档表（2026-12-24 泰哥定）
    # 泰哥原话：「再高的 PPM 就不考虑了」。所以这里不是「线性衰减到很低」，
    # 而是干脆判 0 —— 30 ppm 之外的质量偏差在 LC-MS 里已经不能用
    # 「测量误差」解释（那是几百 mDa 的差别，早就是另一个化合物了）。
    if p > MAX_PPM:
        return 0.0

    for lo, hi, s_lo, s_hi in _MZ_BANDS:
        # ⚠️ 用 `p <= hi` 而不是 `p < hi`，让每个边界值落在**上一档**
        #    （即 5.0 算「0–5 档」拿 90 分）。边界值归属只影响
        #    浮点比较的落点，不影响分数 —— 因为相邻档首尾同值（90=90）。
        if p <= hi:
            if hi == lo:
                return s_hi
            frac = (p - lo) / (hi - lo)
            return s_lo + (s_hi - s_lo) * frac

    # 理论上走不到这里（MAX_PPM 已在上方拦掉），保底返回 0
    return 0.0


def _iso_fit_score(
    obs: dict,
    theo: dict,
    shape_ok: bool | None = None,
    shape_reasons: list[str] | None = None,
) -> tuple[float | None, str]:
    """同位素吻合度 0-100。返回 (分数, 一句话说明)。

    🚨 三个踩过的坑，都在真实数据上验证过
    ==================================
    ① M+2 实测远低于理论，不能因为「M+1 对得上」就放过
       --------------------------------------------------
       m/z 760.5797 的 Top1 `C42H86N3PS3`：理论 M+1 = 49.9%、M+2 = 32.1%，
       实测 M+1 = 21.0%、M+2 = 48.4% —— **M+1 低了一半，M+2 反而更高**。
       第一版把「实测缺失」当「跳过这一项」处理，只剩对得上的那项参与，
       就能给出接近满分。
       一个 32% 的峰不可能凭空消失或缩水，这是硬伤。
       **理论值显著而实测对不上 = 0 分。**

    ② 弱峰的相对误差不能当真
       --------------------
       m/z 182.0812（Tyr）理论 M+2 = 1.1%，实测 0.5%。
       比值 0.45，「差了 55%」，线性扣分打到 56 分 —— 但绝对差只有 0.6%，
       在噪声级别。高分辨谱的 M+2 本来就只有 1%，这点偏差完全正常。
       所以：理论值 < 2% 时，只要绝对偏差 ≤ 0.5%，就算通过。

    🚨 用对数比而不是线性差
    --------------------
    「实测是理论的 2 倍」和「实测是理论的 1/2 倍」错得一样多，
    但线性差算出来是 +100% 和 −50%，不对称。取 log 就对称了。

    🚨 ③「数字对得上」不等于「簇是真的」（2026-12-28）
    ============================================
    前两个坑修的都是「怎么比 M+1/M+2 这两个数」。但还有一个更根本的
    问题：**这两个数比对通过，本身就可能是巧合。**

    实测 768.5390（QC 数据里的真峰）：M+1 实测 52.6% / 理论 50.3%，
    M+2 实测 11.9% / 理论 12.4% —— 两个都漂亮，算出 95 分。
    可 check_isotope_shape 判它是假簇：按碳数推算 M+3 该有 2.28%
    （绝对强度约 36 万，占本谱基峰 0.04%），那个位置**一个峰都没有**。

    真簇不可能缺 M+3。所以这簇是三个不相干的峰碰巧排在该在的位置上。
    这时候再说「M+1/M+2 吻合」毫无意义 —— 它衡量的只是「碰巧碰上了」。

    所以 shape 判伪时把这一项封到 40 分（不是 0，见函数内的理由）。
    """
    import math

    parts: list[float] = []
    notes: list[str] = []

    # ⚠️ 「一个实测值都没有」和「测了但没找到这个峰」是两件事（2026-12-25）
    # ----------------------------------------------------------------
    # 不选文件、也不手填 M+1/M+2 时，obs 是空字典。原来说成
    # 「M+2 理论 30.8% 但实测没有这个峰」—— 用户根本没提供数据，
    # 哪来的「实测没有」？这句话会让人以为自己漏看了谱图里的峰。
    # 分开说：没有实测数据的，只陈述理论值，不冒充实测结论。
    no_obs_at_all = not obs

    for tag, tol in (("M+1", 0.79), ("M+2", 0.95)):
        t = theo.get(tag)
        if t is None or t <= 0:
            continue
        o = obs.get(tag)

        # 理论值显著但实测缺失 —— 硬伤
        if o is None or o <= ISOTOPE_NOISE_PCT:
            if t > 2.0:
                parts.append(0.0)
                if no_obs_at_all:
                    notes.append(f"{tag} 理论 {t:.1f}%，但没有实测数据可对")
                else:
                    notes.append(f"{tag} 理论 {t:.1f}% 但实测没有这个峰")
            continue

        # 弱峰：绝对偏差够小就算通过
        if t < 2.0 and abs(o - t) <= ISOTOPE_NOISE_PCT:
            parts.append(100.0)
            continue

        ratio = max(o, 0.05) / t
        dev = abs(math.log(ratio))
        s = max(0.0, 100.0 * (1.0 - dev / tol))
        parts.append(s)
        if s < 70:
            notes.append(f"{tag} 实测 {o:.1f}% vs 理论 {t:.1f}%（{ratio:.2f} 倍）")

    if not parts:
        return None, "没有可用的实测同位素（只提取到一个峰，无法判断形状）"
    score = sum(parts) / len(parts)

    # 🚨 簇被判伪时，这一项不许给高分（2026-12-28 修的真 bug）
    # ====================================================
    # 实测 m/z 768.5390 上抓到的自相矛盾：
    #   评分板：「同位素吻合 95 分 —— M+1 / M+2 都与理论吻合」
    #   警告条：「M+3 该有 2.28% 却完全没找到，这不是真同位素簇」
    # 两句话不可能同时成立。既然这簇是三个不相干的峰碰巧落在该在的位置，
    # 「M+1/M+2 吻合」就完全没有证据价值 —— 它衡量的只是「碰巧碰上了」。
    #
    # 上一版为什么漏了：`_iso_fit_score` 只拿到 obs / theo 两个字典，
    # 压根不知道 check_isotope_shape 已经把这簇判死。同一份数据，
    # 判定模块说假、打分的模块说好，各说各的。
    #
    # ── 封到多少 ──────────────────────────────────
    # 封 40，不是 0。理由跟「缺一项证据封顶 84」是同一条原则：
    # 判伪说明「这一项不能当依据」，但不等于「实测数据是错的」。
    # M+1、M+2 的强度毕竟是真测出来的，只是不足以证明簇为真。
    # 封 40 让它稳稳落在「明显不合格」区间，同时不抹掉原始数字。
    if shape_ok is False:
        capped = min(score, 40.0)
        why = (shape_reasons or ["簇形状判伪"])[0]
        # 理由原文结尾带「—— 这不是真同位素簇」，跟下面那句话语义重复，
        # 而且原文中间还有「但完全没找到」，拼起来会变成「但…但…」。
        # 截到破折号前，再把尾巴的「，但完全没找到」之类收干净。
        why = why.split("——")[0].strip().rstrip("，,")
        why = why.replace("，但完全没找到", "，却完全没找到")
        return capped, f"M+1 / M+2 数值虽吻合，但{why}，这簇不能当依据"

    if not notes:
        notes.append("M+1 / M+2 都与理论吻合")
    return score, "；".join(notes)


def format_result(res: dict) -> str:
    """把结果排成好读的文字。界面可以直接用，命令行也能用。"""
    if "error" in res and not res.get("candidates"):
        return f"出错了：{res['error']}"

    q = res["query"]
    lines = []
    lines.append("=" * 66)
    lines.append(f"实测 m/z {q['mz']:.4f}   {q['polarity']}   {q['adduct']}   ±{q['ppm']} ppm")
    lines.append(f"中性质量 {res['neutral_mass']:.4f}")

    # 谱图来源
    sp = res.get("spectrum")
    if sp:
        lines.append(
            f"采自 scan {sp['scan']}  RT={sp['rt']:.2f} min  "
            f"（该谱 {sp['n_peaks']} 个峰）"
        )
    lines.append("=" * 66)

    # 同位素实测
    iso = res.get("isotope")
    if iso:
        lines.append("")
        rel = iso["seed_rel_to_base"]
        # ⚠️ 手填同位素时（source=manual）不能报「电荷 1」——2026-12-24
        # 我们根本不知道电荷是多少，是用户自己算好百分比填进来的。
        # 报一个具体的电荷数字是编造，比不报更糟。
        if iso.get("source") == "manual":
            lines.append(f"同位素实测（用户手填，母峰为基准 100%）")
        else:
            lines.append(
                f"同位素实测（电荷 {iso['charge']}，质量 {iso['quality']}，"
                f"母峰占基峰 {rel:.1f}%）"
            )
        parts = []
        for i in iso["isotopes"][1:]:
            parts.append(f"{i['label']}={i['rel']:.1f}%")
        lines.append("  " + ("  ".join(parts) if parts else "（没有找到伴峰）"))

    lines.append("")
    # 报告里也要有评分（2026-12-23）—— 界面上有分数，导出的报告没有就对不上，
    # 用户拿报告去和人讨论时会说不清「当时为什么判高可信」。
    g = grade_result(res)
    if g.get("available"):
        detail = [f"m/z {g['mz_score']}"]
        if g["iso_score"] is not None:
            detail.append(f"同位素 {g['iso_score']}")
        if g["ms2_score"] is not None:
            detail.append(f"二级谱 {g['ms2_score']}")

        lines.append("")
        lines.append(f"评分：{g['total']} 分 {'★' * g['stars']}{'☆' * (5 - g['stars'])}"
                     f"　（{'　'.join(detail)}）")
        if g.get("cap_note"):
            # ⚠️ 别用 "↑" 开头（2026-12-23）——
            # RDBE 那一节里 "↑" 专门表示「这条判据很松」，
            # 同一个符号两个含义，读者会串。这里用括号就行。
            lines.append(f"  （{g['cap_note']}）")

    lines.append(f"可信度：{res['reliability'].upper()} —— {res['reliability_note']}")

    # 二级谱
    ms2 = res.get("ms2")
    if ms2:
        lines.append("")
        snip = f"采自 scan {ms2['scan']}  RT={ms2['rt']:.2f} min  " \
               f"母离子 {ms2['precursor_mz']:.4f}  {ms2['n_frags']} 个碎片"
        lines.append(f"二级谱：{snip}")
        lines.append(f"  {ms2['note']}")

        ch = res.get("ms2_changed_top")
        if ch:
            lines.append("")
            lines.append(
                f"  ⚑ 二级谱换掉了原来的答案：{ch['from']} → {ch['to']}"
            )
            oe, ne = ch.get("old_enrichment"), ch.get("new_enrichment")
            if oe is not None and ne is not None:
                lines.append(
                    f"     原答案碎片吻合度 {oe:.2f}，新答案 {ne:.2f}"
                )

    lines.append("")
    title = (f"候选分子式（共 {res['n_candidates_total']} 个，"
             f"显示前 {len(res['candidates'])} 个）")
    lines.append(title)
    has_ms2 = bool(ms2)
    if has_ms2:
        lines.append(
            f"{'#':>3} {'分子式':<20} {'ppm':>8} {'RDBE':>6} {'相对领先':>8} "
            f"{'理论M+1':>8} {'理论M+2':>8} {'碎片吻合':>9}"
        )
    else:
        lines.append(
            f"{'#':>3} {'分子式':<20} {'ppm':>8} {'RDBE':>6} {'相对领先':>8} "
            f"{'理论M+1':>8} {'理论M+2':>8}"
        )
    lines.append("-" * (80 if has_ms2 else 66))
    for i, c in enumerate(res["candidates"], 1):
        iso_t = c.get("iso_theory") or {}
        m1 = f"{iso_t['M+1']:.1f}" if iso_t.get("M+1") else "  --"
        m2 = f"{iso_t['M+2']:.1f}" if iso_t.get("M+2") else "  --"
        mark = " ←" if i == 1 else ""
        base = (
            f"{i:>3} {c['formula']:<20} {c['ppm']:>+8.2f} {c['rdbe']:>6.1f} "
            f"{_fmt_conf(c['confidence'], is_top=(i == 1)):>7} {m1:>8} {m2:>8}"
        )
        if has_ms2:
            cm = c.get("ms2")
            if not cm or not cm.get("n_frags"):
                ms2col = "   --"
            elif not cm.get("useful", True):
                ms2col = f"  {cm['explain_rate']*100:>3.0f}%·弱"   # 判据对该式无效
            else:
                ms2col = f"  {cm['explain_rate']*100:>3.0f}%/{cm['enrichment']:.2f}"
            base += f"{ms2col:>10}"
        lines.append(base + mark)

    # ── 不饱和度解析（2026-12-23 泰哥要求：能算的算到极致）──
    # 位置：候选表之后、换加合物提示之前。
    # 叙事顺序是「先看全部候选 → 挑第一名细看 → 再问假设对不对」，
    # 把小节插在候选表前面会把这个连读打断。
    #
    # 只对 Top1 做 —— 候选表里每一行都摊开的话，20 个候选 × 20 行
    # 报告会膨胀到没法看，而排第 5 的式子本来也不值得细究。
    if res.get("candidates"):
        lines.extend(rdbe_section_lines(res["candidates"][0]))

    if res.get("adduct_alternatives"):
        lines.append("")
        lines.append("⚠ 换个加合物假设会推出完全不同的答案：")
        lines.append(f"{'加合物':<14} {'中性质量':>11} {'候选数':>7}  {'Top1':<16} 说明")
        lines.append("-" * 66)
        for a in res["adduct_alternatives"]:
            lines.append(
                f"{a['adduct']:<14} {a['neutral_mass']:>11.4f} {a['n_candidates']:>7}  "
                f"{(a['top_formula'] or '--'):<16} {a['description']}"
            )

    if res.get("warnings"):
        lines.append("")
        for w in res["warnings"]:
            lines.append(f"⚠ {w}")

    return "\n".join(lines)
