# -*- coding: utf-8 -*-
"""MS2 用实测碎片检验候选分子式。

核心难题（不解决这模块就是摆设）
------------------------------
「碎片能被某个子式解释」这件事本身几乎没有信息量。
给定 C32H44N4O4，一个 100 Da 的碎片大概率总能凑出某个元素子集。

实测数据（2026-12-22，QC-1_POS）
-------------------------------
在 40~400 Da 随机撒点，看「能否被解释」：

| 候选式 | 0.01Da 固定容差 | 5 ppm | 5ppm + 中性丢失 |
|---|---|---|---|
| C11H24S5 | 零分布 45% | 17% | **3%** |
| C19H4N6 | 82% | 13% | **0%** |
| C10H22O3P2S2 | 85% | 57% | **17%** |
| C23H39NO | 78% | 22% | **3%** |

**只判碎片 → 零分布 77~90%，判据等于没有。**
（0.01 Da 在 300 Da 处 = 33 ppm，太松了，随便一个质量点都能凑出来）

三条修正，都是被数据逼出来的：
1. **容差按 ppm 算**，不按固定 Da —— 高分辨碎片的精度是 ppm 级
2. **碎片和中性丢失必须同时成立** —— 真碎片的丢失也得是小分子（H2O/CO2/CH3）
3. **必须算零分布** —— 判据不知道自己在噪声上的表现，就不知道它有没有用

还有一个反直觉的发现：**杂原子越多的候选式，零分布天然越高**。
C10H22O3P2S2 的零分布（17%）是 C19H4N6（0%）的 17 倍 ——
因为它能解释的东西太多了。所以必须归一化，不能直接比可解释率。

不做的事
--------
- 不做碎片树（SIRIUS fragment tree），2000 行的东西不进这个软件
- 不做分子指纹/结构预测，那是另一个学科
- 不猜结构，只回答「这个分子式配不配得上这堆碎片」

已知限制
--------
子式枚举只覆盖 C/N/O/P/S（CHNOPS 占代谢物 95% 以上）。
含 Cl/Br/Fe 的碎片解释不了 —— 遇到会表现为「解释率偏低」，不会误判为高。
"""

from __future__ import annotations

import random

import core

_PROTON = 1.00727646

# 默认容差。5 ppm 是 Q Exactive / Exploris 级别 MS2 的合理值
DEFAULT_PPM = 5.0

# 零分布采样次数。24 次够稳定，再多也提升不了判别力
N_RANDOM = 24

# 零分布高于这个值，判据已经没区分力了，不该参与决胜
NULL_MAX_USEFUL = 0.60


# ── 子式枚举 ──────────────────────────────────────────────────────
# 元素顺序影响剪枝效率：先放重元素，剩余质量小，后面循环次数少
_ELEM_ORDER = ("S", "P", "O", "N", "C")


def _enumerate_subformulas(mass: float, budget: dict[str, int],
                           tol_da: float, max_solutions: int = 3,
                           node_budget: int = 80000):
    """枚举单同位素质量 ≈ mass、且每个元素不超过 budget 的组合。

    只解 C/N/O/P/S，H 由剩余质量直接算出。
    返回 [(comp_dict, mass_err), ...]。

    ⚠️ 必须限制 H 不超过 budget["H"]（2026-12-22 修）
    -------------------------------------------------
    原来只限制 C/N/O/P/S，H 是算出来的，没跟母式比。
    后果：C11H24S5 的一个 100 Da 碎片会被解成 C2H28 —— H 比母式还多，
    物理上不可能，但程序接受了。这类假解会让「中性丢失」算出负值，
    进而误杀真碎片。

    ⚠️ 元素上界也不能只按质量算
    ---------------------------
    `int(hi / MONO[el]) + 1` 只是理论最大，必须再跟 budget（母式的原子数）取小，
    否则子式可能比母式还大。
    """
    if mass <= 0:
        return []

    lo, hi = mass - tol_da, mass + tol_da
    if hi <= 0:
        return []

    out = []
    nodes = [0]

    # 上界：元素质量和母式原子数双重限制
    ub = {}
    for el in _ELEM_ORDER:
        by_mass = int(hi / core.MONO[el]) + 1
        ub[el] = min(budget.get(el, 0), by_mass)
    h_max = budget.get("H", 0)

    def dfs(idx: int, acc: float, chosen: dict[str, int]):
        if len(out) >= max_solutions:
            return
        nodes[0] += 1
        if nodes[0] > node_budget or acc > hi:
            return

        if idx == len(_ELEM_ORDER):
            rest = mass - acc
            if rest < -tol_da:
                return
            h_base = int(round(rest / core.MONO["H"]))
            for h in (h_base, h_base - 1, h_base + 1):
                if h < 0 or h > h_max:      # ← 关键：H 不能超过母式
                    continue
                comp = dict(chosen)
                if h:
                    comp["H"] = h
                if not comp:
                    continue
                m = core.monoisotopic_mass(comp)
                if lo <= m <= hi:
                    out.append((comp, m - mass))
                    if len(out) >= max_solutions:
                        return
            return

        el = _ELEM_ORDER[idx]
        for n in range(ub[el], -1, -1):
            a2 = acc + core.MONO[el] * n
            if a2 > hi:
                continue        # 这个 n 太大，试小一点的
            chosen[el] = n
            dfs(idx + 1, a2, chosen)
            chosen.pop(el, None)
            if len(out) >= max_solutions or nodes[0] > node_budget:
                return

    dfs(0, 0.0, {})
    return out


def _residual(comp: dict[str, int], sub: dict[str, int]):
    """comp 减掉 sub 之后剩下什么。sub 不是 comp 的子集时返回 None。"""
    loss = {}
    for el, n in comp.items():
        d = n - sub.get(el, 0)
        if d < 0:
            return None
        if d:
            loss[el] = d
    return loss or None


# ── 判据：碎片能被解释 ────────────────────────────────────────────
def _shifts(polarity: str) -> tuple[float, ...]:
    """碎片 m/z → 子式中性质量的候选偏移。

    正离子 CID 的碎片多为偶电子离子 [F+H]+；也可能是自由基阳离子 F+·。
    两种都试，只要一种对得上就算能解释 —— 宁可宽一点，
    反正后面还有中性丢失把关。
    """
    return (0.0, _PROTON) if polarity.upper() == "POS" else (0.0, -_PROTON)


def explain_detail(frag_mz: float, comp: dict[str, int], polarity: str = "POS",
                   ppm: float = DEFAULT_PPM, precursor_neutral: float | None = None,
                   node_budget: int = 80000) -> dict:
    """解释一个碎片：给出**子式**和**中性丢失**，不只是「能/不能」。

    can_explain 只回答是或否，但用户看谱图时想知道的是
    「这个 86.0965 到底是母式的哪一块」。所以这个函数把中间过程
    全部返回出来：

    {
      "ok": True/False,
      "ion": "C5H12N+",            # 碎片离子式（含电荷形式，POS 下 +H）
      "neutral": "C5H12N",         # 子式中性组成
      "loss": "CO2",               # 中性丢失（可能为 None）
      "loss_mass": 43.9898,
      "ppm": 1.2,                  # 实测 vs 理论偏差
      "radical": False,            # 是否为自由基（不带 +H）
    }

    为什么先试 [F+H]+ 再试 F+·：正离子 CID 的偶电子离子更常见，
    但自由基阳离子并不罕见。两个都试，哪个对上就用哪个 ——
    这不是宽松，因为**中性丢失的自洽性检查**会把假的挡掉。
    """
    out = {"ok": False, "ion": None, "neutral": None, "loss": None,
           "loss_mass": None, "ppm": None, "radical": False}
    tol = max(frag_mz * ppm * 1e-6, 1e-4)

    for shift in _shifts(polarity):
        target = frag_mz - shift
        if target <= 0:
            continue
        for sub, err in _enumerate_subformulas(target, comp, tol,
                                               max_solutions=3,
                                               node_budget=node_budget):
            loss = _residual(comp, sub)
            lmass = None
            if loss is not None:
                lmass = core.monoisotopic_mass(loss)
                if lmass < 1.0:
                    continue
                if precursor_neutral is not None and lmass > precursor_neutral:
                    continue
            elif precursor_neutral is not None:
                # 没有中性丢失 = 子式就是整个母式（残余母离子）
                pass
            theo = core.monoisotopic_mass(sub) + shift
            # ── 离子式怎么写（2026-12-22 泰哥追问「你咋知道是亮氨酸」后修） ──
            # 踩过的坑：原来直接输出 `子式 + "+"`，于是 86.0965 写成 **C5H11N+**。
            # 但 C5H11N 的中性质量是 85.0891，加一个质子才是 86.0964 ——
            # 也就是说那个离子实际含 **12 个氢**，写 C5H11N+ 少了一个氢，
            # 懂化学的人一眼就能看出不对（等于说这个离子有 85 Da，测到 86）。
            #
            # 正确写法：正离子 CID 的偶电子离子是 [F+H]+，
            # 所以要把质子加进式子里 → C5H12N+（这才是 86.0965 的真身）。
            # 自由基阳离子没加质子，式子就是中性组成本身 → C4H10NO+·。
            #
            # 这个错误不改变任何判定（打分用的是质量，不是字符串），
            # 但会误导用户 —— 尤其泰哥这种天天看谱的人，
            # 写错了比不写更糟。
            if shift > 0:                      # POS: [F+H]+
                ion_comp = dict(sub)
                ion_comp["H"] = ion_comp.get("H", 0) + 1
                ion_txt = core.format_formula(ion_comp) + "+"
            elif shift < 0:                    # NEG: [F−H]−
                ion_comp = dict(sub)
                ion_comp["H"] = ion_comp.get("H", 0) - 1
                if ion_comp["H"] <= 0:
                    ion_comp.pop("H")
                ion_txt = core.format_formula(ion_comp) + "−"
            else:                              # 自由基阳离子 F+·
                ion_txt = core.format_formula(sub) + "+·"
            out.update({
                "ok": True,
                "ion": ion_txt,
                "neutral": core.format_formula(sub),
                "loss": core.format_formula(loss) if loss else None,
                "loss_mass": lmass,
                "ppm": (frag_mz - theo) / theo * 1e6 if theo else None,
                "radical": shift == 0.0,
            })
            return out
    return out


def can_explain(frag_mz: float, comp: dict[str, int], polarity: str = "POS",
                ppm: float = DEFAULT_PPM, require_loss: bool = True,
                precursor_neutral: float | None = None,
                node_budget: int = 80000) -> bool:
    """这个碎片 m/z 能不能被 comp 解释。

    require_loss=True 时，还要求「母式减子式」剩下的中性丢失也质量自洽
    （即丢失的是个真东西，不是负质量或零）。这是把零分布从 60% 压到 10% 的关键。
    """
    tol = max(frag_mz * ppm * 1e-6, 1e-4)

    for shift in _shifts(polarity):
        target = frag_mz - shift
        if target <= 0:
            continue
        for sub, _ in _enumerate_subformulas(target, comp, tol,
                                             max_solutions=3,
                                             node_budget=node_budget):
            if not require_loss:
                return True
            loss = _residual(comp, sub)
            if loss is None:
                continue
            lmass = core.monoisotopic_mass(loss)
            # 丢失必须是个像样的中性小分子：1 Da 起，且不超过母体
            if lmass < 1.0:
                continue
            if precursor_neutral is not None and lmass > precursor_neutral:
                continue
            return True
    return False


# ── 碎片预处理 ────────────────────────────────────────────────────
_NEUTRON = 1.0033548    # 13C 与 12C 的质量差，用来认同位素峰
_MASS_H = 1.00782503    # 氢原子质量，最小可能的中性丢失
_MASS_H2O = 18.01056468


def pick_fragments(peaks, precursor_mz: float, top_k: int = 12,
                   min_mz: float = 40.0, iso_tol_da: float = 0.02,
                   min_neutral_loss: float = _MASS_H):
    """从一张 MS2 谱里挑出最有信息量的碎片。

    三个必须做的过滤
    ---------------
    1. **丢掉「不可能是碎片」的峰**：见下面「母离子区」。
    2. **去掉同位素峰**：与某个更强的已选峰差 k×1.00335 → 是同位素。
    3. **去掉太小的碎片**：< 40 Da 的元素组合太少（C3H4 之类），
       解释率接近 100%，同样没信息量。

    母离子区判据（2026-12-22 泰哥拿 Xcalibur 对照后的最终版）
    -----------------------------------------------------
    核心是一条物理约束，不是经验阈值：

        **CID 的碎片必须比母离子轻至少一个 H（1.00783 Da）。**

    因为碰撞活化的最小中性丢失就是丢一个氢原子，没有比这更轻的。
    所以 `m/z > 母离子 − 1.0078` 的峰**在物理上不可能是碎片**，
    不管它有多强。这一条把三类东西一起挡住了：
      - 没打碎的残余母离子（Δ ≈ 0）
      - 它的同位素峰（Δ = +1.0034、+2.0068）
      - **共隔离进来的另一个母离子**（见下）

    ### 为什么不能只看「离母离子多远」

    中间试过两版纯经验判据，都翻车了：

    *第一版*：`|Δ| > 1.5 Da` 一刀切 —— 结果是对的，但理由说不清，
    而且我当时误以为是 bug（以为删掉了真碎片 132.0810）。

    *第二版*：加强度门槛「≥母峰 30% 才算残余母离子」—— 错得更明显。
    3724 / 3812 / 3900 的母峰残留只有 29.9% / 24.3% / 23.0%，
    刚好掉到门槛下，**母峰反而被当成碎片留在表里**。
    DDA 的母峰残留比例随碰撞效率在 20~60% 之间大幅波动，
    根本不存在能分开「母峰」和「卫星峰」的固定百分比。

    ### 132.0810 的教训

    3542 这张谱里有个 5.64% 的峰在 132.0810，看着像「第四强的真碎片」
    （Xcalibur 也老老实实列出来了）。但查 scan 3597 发现
    **它的母离子正好是 132.081** —— 这是 DDA 隔离窗口里混进来的
    **另一个化合物的母离子本身**，不是 132.1021 的碎片。

    如果按「强度高就是真碎片」把它留下，它会以 5.64% 的权重
    被判成「解释不了」，**直接冤枉正确的分子式**。
    物理约束（比母离子轻 ≥ H）比任何强度规则都可靠。

    ⚠️ 但这不意味着「共隔离的碎片」都被解决了：
    比母离子轻的混入离子碎片仍然会进来（比如 3631 的 134.1072
    是另一个母离子的碎片，它比 132 重，会被这条规则挡掉，
    但如果混入的是更重的化合物，它的碎片会更轻，就挡不住）。
    这类只能靠 `spectra.assess_ms2_quality` 在整谱层面判共隔离。

    返回 [(mz, intensity), ...]，按强度降序。
    """
    if not peaks:
        return []

    max_i = max((i for _, i in peaks), default=0.0)
    if max_i <= 0:
        return []

    # 比这个质量更重的峰，物理上不可能是母离子的碎片
    heaviest_fragment = precursor_mz - min_neutral_loss

    cand = []
    for m, i in peaks:
        m = float(m)
        i = float(i)
        if i <= 0 or m < min_mz:
            continue
        if m > heaviest_fragment + iso_tol_da:   # 母离子区 / 共隔离 / 同位素
            continue
        cand.append((m, i))
    if not cand:
        return []
    cand.sort(key=lambda x: -x[1])

    picked: list[tuple[float, float]] = []
    for m, inten in cand:
        is_iso = False
        for pm, pint in picked:
            d = m - pm
            if d <= 0:
                continue
            for k in (1, 2, 3):
                if abs(d - k * _NEUTRON) < iso_tol_da and inten < 0.34 * pint:
                    is_iso = True
                    break
            if is_iso:
                break
        if is_iso:
            continue
        picked.append((m, inten))
        if len(picked) >= top_k:
            break
    return picked


def classify_peaks(peaks, precursor_mz: float, top_k: int = 12,
                   min_mz: float = 40.0, iso_tol_da: float = 0.02,
                   min_neutral_loss: float = _MASS_H) -> list[dict]:
    """把**整张谱的每一个峰**都标上身份，不只是挑出参与打分的碎片。

    为什么要这么做（2026-12-22 泰哥的原话）
    ------------------------------------
    「说是碎片列表，谁说不可以有母离子啊，你只要后面解释说清楚不就行了吗？
      能量小的时候母离子就是跟子离子在一张图里啊，这太正常了。」

    他是对的。我原来把母离子、同位素、共隔离离子全从表格里删掉，
    结果用户拿 Xcalibur 一对就发现「少了几个峰」，反而怀疑数据读错了。
    **隐藏不等于干净，说清楚才是。**

    所以改成：整张谱全列出来，每个峰标一个角色 ——

      "fragment"    参与打分的碎片
      "precursor"   没打碎的母离子本身
      "isotope"     碎片或母离子的同位素峰
      "coiso"       共隔离进来的**别的**母离子（比母离子还重 ≥1 Da，
                    物理上不可能是本离子的碎片）
      "minor"       太弱或太小，没进 top_k，但它是真的碎片

    返回按强度降序的 dict 列表，每项含 mz / intensity / rel / role / note。
    """
    if not peaks:
        return []

    max_i = max((i for _, i in peaks), default=0.0)
    if max_i <= 0:
        return []

    heaviest_fragment = precursor_mz - min_neutral_loss
    frag_list = pick_fragments(peaks, precursor_mz, top_k=top_k,
                               min_mz=min_mz, iso_tol_da=iso_tol_da,
                               min_neutral_loss=min_neutral_loss)
    frag_set = {(round(m, 4), round(i, 1)) for m, i in frag_list}

    # 强峰集合（用来判某个弱峰是不是它的同位素）
    strong = [(m, i) for m, i in peaks if i >= 0.02 * max_i]

    out = []
    for m, i in peaks:
        m, i = float(m), float(i)
        if i <= 0:
            continue
        rel = i / max_i * 100.0
        d = m - precursor_mz
        role, note = "fragment", ""

        if (round(m, 4), round(i, 1)) in frag_set:
            role, note = "fragment", ""
        elif m < min_mz:
            role, note = "minor", f"小于 {min_mz:.0f} Da，判别力弱"
        elif abs(d) <= iso_tol_da:
            role, note = "precursor", ""
        elif d > iso_tol_da:
            # 比母离子重：只能是被共隔离进来的别的离子
            role, note = "coiso", f"比母离子重 {d:+.2f} Da，不可能是碎片"
        elif m > heaviest_fragment + iso_tol_da:
            role, note = "coiso", f"只比母离子轻 {abs(d):.2f} Da（不足 1 个 H），不可能是碎片"
        else:
            # 在合理碎片质量范围内但没进 top_k：可能是同位素，也可能只是太弱
            iso_of = None
            for sm, si in strong:
                if si <= i:
                    continue
                for k in (1, 2, 3):
                    if abs((m - sm) - k * _NEUTRON) <= iso_tol_da and i < 0.34 * si:
                        iso_of = sm
                        break
                if iso_of:
                    break
            if iso_of:
                role = "isotope"
                note = f"是 {iso_of:.4f} 的同位素峰"
            elif abs(d) <= 1.5:
                role = "minor"
                note = "可能是母峰的裂分/拖尾"
            else:
                role = "minor"
                note = f"强度在前 {top_k} 之外，未参与打分"

        out.append({"mz": m, "intensity": i, "rel": rel,
                    "role": role, "note": note})
    out.sort(key=lambda x: -x["intensity"])
    return out


# ── 打分：实测可解释率 vs 零分布 ───────────────────────────────────
def score_candidate_ms2(comp: dict[str, int], fragments, polarity: str = "POS",
                        ppm: float = DEFAULT_PPM, n_random: int = N_RANDOM,
                        seed: int = 0, precursor_neutral: float | None = None) -> dict:
    """一个候选式对一堆碎片的吻合程度。

    返回
    ----
    {
      "n_frags", "n_explained", "explain_rate",
      "null_rate",      # 随机质量点的可解释率
      "enrichment",     # 归一化后的超出量 0~1
      "useful",         # 判据本身是否还有区分力（null_rate 没高到失控）
      "detail": [(mz, bool), ...],          # 只用是/否（保持向后兼容）
      "assign": {mz: {ion, neutral, loss, ppm, radical}},   # 带子式和中性丢失
    }

    `assign` 是 2026-12-22 加的 —— 泰哥要求「把每个碎片对应的分子式也写上」。
    只给 ✓/✗ 没法让人判断「这个解释合理吗」，给了子式才能自己看：
    比如 86.0965 → C5H12N+（丢 CO2），一眼就知道是亚胺离子，合理。
    """
    if not fragments:
        return {"n_frags": 0, "n_explained": 0, "explain_rate": 0.0,
                "null_rate": 0.0, "enrichment": 0.0, "useful": False,
                "detail": [], "assign": {}}

    assign = {}
    detail = []
    for mz, _ in fragments:
        d = explain_detail(mz, comp, polarity, ppm,
                           precursor_neutral=precursor_neutral)
        assign[round(mz, 4)] = d
        detail.append((mz, d["ok"]))
    n = len(detail)
    n_expl = sum(1 for _, ok in detail if ok)
    rate = n_expl / n

    # ---- 零分布：同质量范围随机撒点 ----
    masses = [mz for mz, _ in fragments]
    lo, hi = min(masses), max(masses)
    rng = random.Random(seed)
    null_hits = 0
    for _ in range(n_random):
        m = rng.uniform(lo, hi)
        if can_explain(m, comp, polarity, ppm,
                       precursor_neutral=precursor_neutral):
            null_hits += 1
    null_rate = null_hits / n_random if n_random else 0.0

    denom = 1.0 - null_rate
    enrich = (rate - null_rate) / denom if denom > 1e-6 else 0.0
    enrich = max(0.0, min(1.0, enrich))

    return {
        "n_frags": n,
        "n_explained": n_expl,
        "explain_rate": rate,
        "null_rate": null_rate,
        "enrichment": enrich,
        "useful": null_rate <= NULL_MAX_USEFUL,
        "detail": detail,
        "assign": assign,
    }


# ── 档位：MS2 是强证据，用分层不用加权 ────────────────────────────
def ms2_tier(m: dict | None) -> int:
    """把吻合程度压成一个档位，越小越好。

    ⚠️ 为什么分档而不是加权进 score
    ------------------------------
    奥卡姆剃刀那次的教训 —— 加权等于给某一项开后门，
    让「拟合好」能压倒「证据类型不同」。MS2 是比质量/同位素
    强一个量级的证据，必须单独分层。

    返回：
      0 = 碎片高度吻合（真正的正证据）
      1 = 说不清（碎片太少 / 判据失效 / 中等吻合）→ 不参与决胜
      2 = 明显解释不了（真正的负证据）
    """
    if not m or m.get("n_frags", 0) < 4:
        return 1
    if not m.get("useful", True):
        # 零分布太高，这个候选式什么都能解释，判据对它无效 —— 不给档位
        return 1
    rate, enr = m["explain_rate"], m["enrichment"]
    if rate >= 0.60 and enr >= 0.45:
        return 0
    if rate <= 0.25 and enr < 0.20:
        return 2
    return 1


def _absolute_isotope_ok(c: dict, observed_m1, observed_m2) -> bool:
    """这个候选式的理论同位素跟实测对得上吗（绝对拟合，不是相对排名）。

    门槛跟 solve._assess_reliability 保持一致：
      M+1 比值 0.6~1.7 倍，M+2 比值 0.35~2.8 倍
    """
    theo = c.get("iso_theory") or {}
    if observed_m1 is not None and theo.get("M+1"):
        r1 = observed_m1 / theo["M+1"]
        if not (0.6 <= r1 <= 1.7):
            return False
    if observed_m2 is not None and theo.get("M+2"):
        r2 = observed_m2 / theo["M+2"]
        if not (0.35 <= r2 <= 2.8):
            return False
    return True


def annotate_candidates(candidates, fragments, polarity: str = "POS",
                        ppm: float = DEFAULT_PPM, max_candidates: int = 12,
                        n_random: int = N_RANDOM,
                        precursor_neutral: float | None = None,
                        observed_m1: float | None = None,
                        observed_m2: float | None = None) -> list[dict]:
    """给候选式挂上 MS2 字段并按 (同位素硬失败, MS2档位, 原score) 重排。

    ⚠️⚠️ 最重要的一条约束：MS2 不许「救活」同位素不吻合的候选
    ------------------------------------------------------
    2026-12-22 真实数据踩到的坑（m/z 317.0564）：

    | 候选式 | 质量偏差 | 理论M+2 | 实测M+2 | MS2 吻合 |
    |---|---|---|---|---|
    | C10H14N4O4P2 | **-0.30 ppm** | 1.6% | 1.8% | 0.48 |
    | C10H12N4O6S  | **-4.33 ppm** | 7.1% | 1.8% | **0.73** |

    质量 + 同位素两项都强烈指向第一个；只有 MS2 指向第二个。
    如果按「MS2 档位优先」排序，第二个会被顶到第一 —— 而它跟实测
    同位素差了 **4 倍**，物理上根本不可能是这个分子。

    **根因**：MS2 子式匹配只回答「碎片配不配得上这个式子」。
    这是**必要条件，不是充分条件** —— 含杂原子多的式子什么都配得上
    （这也是零分布高得离谱的原因）。而同位素不吻合是量化的硬冲突。

    **原则（这是第三次犯同一类错，必须写死）**：
    > 弱证据只能**否证**，不能**证成**。
    > 已经过不了硬检验的候选，任何软证据都不许把它捞回来。

    所以排序键是三层：先看有没有硬失败，再看 MS2 档位，最后看原分数。
    """
    if not fragments or not candidates:
        for c in candidates or []:
            c.setdefault("ms2", None)
            c.setdefault("ms2_tier", 1)
            c.setdefault("iso_hard_fail", False)
            c.setdefault("confidence", 0.0)
        _renormalize(candidates or [])
        return candidates or []

    for i, c in enumerate(candidates):
        # 同位素绝对拟合 —— 这是硬检验，先算
        c["iso_hard_fail"] = not _absolute_isotope_ok(c, observed_m1, observed_m2)

        if i < max_candidates:
            c["ms2"] = score_candidate_ms2(
                c["comp"], fragments, polarity, ppm,
                n_random=n_random, seed=i,
                precursor_neutral=precursor_neutral,
            )
            c["ms2_tier"] = ms2_tier(c["ms2"])
        else:
            c["ms2"] = None
            c["ms2_tier"] = 1

    # ── 排序键（2026-12-23 修了一个真 bug） ──
    # 🚨 原来的写法：`c.get("ms2_tier", 1)` 直接当排序键，
    #    等于「档位 1（说不清）优于档位 2（明显解释不了）」。
    #
    #    后果（实测 m/z 181.0707，一个只占基峰 0.22% 的噪声峰）：
    #      C7H16OS2  质量偏差 +4.63 ppm，MS2 解释率 25%  → tier 1
    #      C6H12O6   质量偏差 -0.20 ppm，MS2 解释率 17%  → tier 2
    #    结果 C7H16OS2 排第一 —— **质量偏差差 21 倍，却被「MS2 没看出来」
    #    抬到前面**。这是拿「没有信息」当正证据用，正好违反本项目原则。
    #
    # 🚨 但只把 1 和 2 合并也不够（第二版还是错的）：
    #    那两个候选的 MS2 解释率只差 8 个百分点（25% vs 17%），
    #    这么小的差别凭什么压过 21 倍的质量差距？**凭什么都不该。**
    #
    # 现在的做法：**只有 tier 0（真正的正证据）能上升**，
    # 其余全部退回按 score 排。理由：
    #   - tier 0 是「碎片高度吻合」，这是从无到有的发现，值得抬
    #   - tier 2 是「碎片解释不了」，但这个判据的零分布有 3~17%，
    #     在一张只有 12 个碎片的谱上，17% 解释率完全可能是运气，
    #     **不足以把质量证据好 21 倍的候选按下去**
    #   - 真正的负证据（同位素物理冲突）由 iso_hard_fail 负责，
    #     那条是量化的、硬的，不依赖统计
    _TIER_RANK = {0: 0}      # 只有 tier 0 有优先权，其余一律 1

    candidates.sort(key=lambda c: (
        1 if c.get("iso_hard_fail") else 0,           # ① 硬失败一律沉底
        _TIER_RANK.get(c.get("ms2_tier", 1), 1),      # ② 仅 tier 0 优先
        -c.get("score", 0.0),                         # ③ 其余全按分数
    ))
    _renormalize(candidates)
    return candidates


def _renormalize(candidates) -> None:
    """重算 confidence（原地修改）。

    算法：`softmax(score + 档位惩罚)`，全局一次算完，不分层。

    ⚠️ 为什么不用「分组 softmax」（2026-12-22 三次返工后定稿）
    ------------------------------------------------------
    第一版：只对 score 做 softmax → 重排后置信度和排名对不上，
           出现「第 1 名 0.0%、第 3 名 83.2%」。
    第二版：按 (硬失败, 档位) 分组，组内 softmax → 数学上有副作用：
           某个档位组里只有 1 个候选时组内值 = 1.0，乘权重后
           可能**超过**前一组排名靠后的候选。实测出现第 2 名 1.4%、
           第 3 名 5.2%，排后面的更自信。
    第三版（现在）：把档位折成一个**加法惩罚**，跟 score 加在一起
           做一次全局 softmax。这样：
             · 分数差是绝对的（不再被组内摊薄压成 0.0%）
             · 排序键和置信度用的是同一个数，单调性天然成立，不用事后截断

    惩罚值怎么定的：score 是负对数似然，差 8 约等于「弱 3000 倍」。
      MS2 档位 1（说不清） → -3，轻微降权（不要压过头，它只是「说不清」）
      MS2 档位 2（明显不符）→ -8，明显降低
      同位素硬失败        → -14，压到很低

    这些是**显示口径**，不参与排序 —— 排序仍然是 (硬失败, 档位, score) 三层。

    ⚠️ 惩罚值不能设太大（2026-12-22 教训）
    -------------------------------------
    一开始设 -6/-18/-40，结果第 3 名往后全变成 `6e-47%` / `2e-138%`。
    这种数值没有实用价值，用户也看不懂。
    **置信度是显示用的，不是物理量，不该追求极端分离。**
    现在调到 -3/-8/-14，让数值落在 0.1%~10% 的可读区间。
    """
    if not candidates:
        return

    # 🚨 惩罚值必须和排序键用同一套规则（2026-12-23 修）
    # --------------------------------------------------
    # 排序键已经改成「只有 tier 0 优先，其余靠 score」，
    # 但这里原来还是 tier1 −3 / tier2 −8 —— 两套规则打架，结果出现
    # 「排名第 1 置信度 0.44，排名第 2 置信度 0.56」的自相矛盾。
    #
    # 现在统一：tier 0 给一点加成（正证据确实值得），
    # tier 1 / 2 一律不扣（它们都只是「没说清」，没有强弱之分）。
    # 只有 iso_hard_fail 保持重罚 —— 那是量化硬冲突，性质不同。
    TIER_BONUS = {0: 1.5}
    FAIL_PENALTY = -14.0

    combined = []
    for c in candidates:
        v = c.get("score", 0.0)
        if c.get("iso_hard_fail"):
            v += FAIL_PENALTY
        else:
            v += TIER_BONUS.get(c.get("ms2_tier"), 0.0)
        combined.append(v)

    m = max(combined)
    exps = [2.718281828459045 ** (v - m) for v in combined]
    tot = sum(exps)
    if tot <= 0:
        for c in candidates:
            c["confidence"] = 0.0
        return
    for c, e in zip(candidates, exps):
        c["confidence"] = e / tot


def summarize(fragments, best_ms2: dict | None) -> str:
    """一句人话描述 MS2 干了什么。"""
    if not fragments:
        return "没有二级谱"
    if not best_ms2:
        return f"{len(fragments)} 个碎片，未参与打分"
    n, e = best_ms2["n_frags"], best_ms2["n_explained"]
    nr = best_ms2["null_rate"] * 100
    if not best_ms2.get("useful", True):
        return (f"{e}/{n} 个碎片能解释，但随机质量也有 {nr:.0f}% 能解释 —— "
                f"这个分子式什么都能凑，碎片对它没有区分力")
    if e == n:
        return (f"{n} 个碎片全部能解释（随机质量只有 {nr:.0f}% 能解释，"
                f"超出量 {best_ms2['enrichment']:.2f}）")
    return (f"{n} 个碎片中 {e} 个能解释，随机质量可解释率 {nr:.0f}%，"
            f"超出量 {best_ms2['enrichment']:.2f}")
