"""同位素簇提取：从实测谱图里把同一个化合物的同位素峰组识别出来。

这是整个软件最关键、也最容易出错的一步。

难点：
1. **峰间距 1/z Da，不是固定 1 Da** —— 双电荷是 0.5，三电荷是 0.33。必须先定电荷。
2. **m/z 1000 附近同位素峰会糊在一起** —— 分辨率不够时 [M+H]+ 的 M+1 和 M+2 
   实际上是多个峰叠加，峰顶位置会偏移。
3. **共流出/背景干扰** —— 目标峰附近可能有别的化合物，不能一看到 1 Da 间距就收进来。
4. **加合物共存** —— 同一化合物可能有 [M+H]+ 和 [M+Na]+，反过来可以互相印证。

本模块只做「从一张峰表里圈出同位素簇」，不做分子式推断。
所有阈值显式传入，不埋魔法数。

⚠️ 2026-12-22 加的一层：**假簇判别**
真实数据里踩到的坑：拿一个背景峰（强度只有基峰 0.196%）当种子，硬凑出了
M+1=50.5%、M+2=36.4% 的"同位素簇"，间距还差 -2.9 mDa。看起来像真的，
实际上纯属噪声巧合。

判据不是"间距对不对"（噪声也能凑出 1.0034），而是**同位素衰减形状**：
从一个已知的 M+1 反推碳数，就能预测 M+2 和 M+3 该有多高。
真簇的实测值和预测值在 0.4-2.5 倍内；假簇的 M+2 会冒出预测值的 3 倍，
且 M+3 该出现却完全没有。
"""

from __future__ import annotations

# 常用元素的同位素质量偏移（用于先验判断，不做定量）
C13_SHIFT = 1.00335483507
N15_SHIFT = 0.99703489000
S34_SHIFT = 1.99579583000

# 纯碳近似的天然丰度系数（%单位），用于反推碳数与预测高阶同位素
_C13_ABUND = 0.0107      # 13C 天然丰度（分数），0.0107 = 1.07%
_C13_PCT = _C13_ABUND * 100


def group_isotopes(
    peaks: list[tuple[float, float]],
    seed_mz: float,
    max_charge: int = 3,
    mass_tol_da: float = 0.02,
    min_rel_intensity: float = 0.1,
    max_isotope: int = 4,
    mz_window: float = 6.0,
) -> dict:
    """从峰表中提取以 seed_mz 为单同位素峰的簇。

    参数
    ----
    peaks : [(m/z, intensity), ...]  已质心化的峰表，按 m/z 升序
    seed_mz : 用户点选/输入的峰（单同位素峰）
    max_charge : 最高尝试电荷数
    mass_tol_da : 匹配容差（Da）。高分辨下 0.01-0.02 合适
    min_rel_intensity : 相对强度下限，低于此值视为噪声
    max_isotope : 最多看 M+n 到几
    mz_window : 搜索窗口宽度（Da）

    返回
    ----
    {
      "seed_mz": float,
      "seed_intensity": float,
      "charge": int,           # 最佳电荷数
      "isotopes": [{"label":"M+1","mz":..,"intensity":..,"rel":..,"ppm":..}, ...],
      "ratios": {"M+1": float, "M+2": float, ...},   # 相对 M 的百分比
      "quality": "good"|"fair"|"poor",
      "warnings": [str, ...],
    }
    """
    warnings: list[str] = []

    if not peaks:
        return {"error": "峰表为空", "charge": 1, "isotopes": [], "ratios": {}, "warnings": warnings}

    # 按 m/z 排序（防止上游没排）
    peaks = sorted(peaks, key=lambda p: p[0])

    seed_int = _intensity_at(peaks, seed_mz, mass_tol_da)
    if seed_int is None:
        return {
            "error": f"在 {seed_mz:.4f} 附近没有找到峰",
            "charge": 1, "isotopes": [], "ratios": {}, "warnings": warnings,
        }

    # ---- 定电荷：用 M+1 的位移去试 ----
    best_charge, best_hits = 1, -1
    for z in range(1, max_charge + 1):
        shift = C13_SHIFT / z
        hits = 0
        for n in range(1, max_isotope + 1):
            target = seed_mz + shift * n
            if target > seed_mz + mz_window:
                break
            if _intensity_at(peaks, target, mass_tol_da) is not None:
                hits += 1
        # 电荷越高，间距越小，越容易"碰巧"命中，所以要求命中数更多才认可
        score = hits - (z - 1) * 0.5
        if score > best_hits:
            best_hits, best_charge = score, z

    charge = best_charge
    if best_hits <= 0:
        warnings.append("没有找到任何同位素伴峰，可能强度太低或数据未质心化")
        charge = 1

    # ---- 逐个提取 ----
    isotopes = [{"label": "M", "mz": seed_mz, "intensity": seed_int, "rel": 100.0, "ppm": 0.0}]
    shift = C13_SHIFT / charge

    for n in range(1, max_isotope + 1):
        target = seed_mz + shift * n
        if target > seed_mz + mz_window:
            break
        hit = _nearest_peak(peaks, target, mass_tol_da)
        if hit is None:
            break
        mz, it = hit
        rel = it / seed_int * 100 if seed_int > 0 else 0.0
        if rel < min_rel_intensity:
            warnings.append(f"M+{n} 相对强度仅 {rel:.2f}%，低于阈值 {min_rel_intensity}%，已忽略")
            break
        isotopes.append({
            "label": f"M+{n}",
            "mz": mz,
            "intensity": it,
            "rel": rel,
            "ppm": (mz - target) / target * 1e6,
        })

    # ---- 质量评估 ----
    quality, qwarn = _assess_quality(isotopes, seed_int, mass_tol_da)
    warnings.extend(qwarn)

    # ---- 形状判别：这簇是真的还是噪声凑的 ----
    shape = check_isotope_shape(isotopes)
    if not shape["ok"]:
        quality = "poor"
        warnings.extend(shape["reasons"])

    # ---- 种子峰太弱的提醒 ----
    base_peak = max(it for _, it in peaks) if peaks else 0
    seed_rel = seed_int / base_peak * 100 if base_peak > 0 else 0.0
    if seed_rel < 0.5:
        warnings.append(
            f"种子峰仅占基峰 {seed_rel:.3f}%，这么弱的峰做同位素分析不可靠"
        )

    ratios = {i["label"]: i["rel"] for i in isotopes if i["label"] != "M"}

    return {
        "seed_mz": seed_mz,
        "seed_intensity": seed_int,
        "seed_rel_to_base": seed_rel,
        "charge": charge,
        "shift": shift,
        "isotopes": isotopes,
        "ratios": ratios,
        "quality": quality,
        "shape": shape,
        "warnings": warnings,
    }


def _intensity_at(peaks, target_mz, tol):
    p = _nearest_peak(peaks, target_mz, tol)
    return None if p is None else p[1]


def _nearest_peak(peaks, target_mz, tol):
    """在容差内找**最强**的峰（不是最近的），返回 (mz, intensity) 或 None。

    🚨 为什么用最强而不是最近（2026-12-22 泰哥实测发现）
    ------------------------------------------------
    m/z 132.1025 找 M+2 时（理论位置 134.1088，容差 0.02 Da）：
    | 峰 | 距理论位置 | 强度 |
    |---|---|---|
    | 134.1062 | 0.0026 Da | **0.41%** ← 真正的 M+2 |
    | 134.1089 | 0.0001 Da | 0.07%  ← 被「最近」选中 |

    结果程序拿了一个 0.07% 的噪声峰当 M+2，算出「M+2 实测 0.08%」，
    然后判定「M+1=6.5%、M+2=0.08% 无法解释」→ 整个簇质量判 poor。
    **而真正该用的 0.41% 峰就在旁边，差 2.6 mDa。**

    根源：**质心峰的质量轴误差只有几个 mDa（高分辨下 ±2 ppm），
    但强度差异可以是十几倍。** 用「最近」等于假设质量轴完美，
    而现实里噪声峰无处不在，恰好落在理论位置上的那个多半是噪声。

    所以判据应该是：**在容差内，谁强用谁。**
    容差本身就是「同一个质量」的允许范围，范围内的峰都是候选，
    有信号的那个才是真的。
    """
    best = None
    best_i = -1.0
    for mz, it in peaks:
        if abs(mz - target_mz) > tol:
            continue
        if it > best_i:
            best_i = it
            best = (mz, it)
    return best


def _assess_quality(isotopes, seed_int, tol):
    """判断这个簇的可信度。"""
    warnings = []
    if len(isotopes) < 2:
        return "poor", ["只有单同位素峰，无法用于分子式推断"]

    # 检查 M+1 的 ppm 偏差：如果偏太多，说明可能不是同一个化合物
    m1 = next((i for i in isotopes if i["label"] == "M+1"), None)
    if m1 and abs(m1["ppm"]) > tol / m1["mz"] * 1e6:
        warnings.append(f"M+1 质量偏差 {m1['ppm']:+.1f} ppm，偏大")

    # 检查强度单调性：同位素峰一般应该递减（除非 M 本身很低，如含 Cl/Br）
    rels = [i["rel"] for i in isotopes[1:]]
    if len(rels) >= 2 and rels[0] < rels[1] * 0.5:
        warnings.append("M+1 明显低于 M+2，可能含 Cl/Br 或存在共流出干扰")

    if len(isotopes) >= 3:
        return "good", warnings
    return "fair", warnings


def check_isotope_shape(isotopes: list[dict], min_rel: float = 0.5) -> dict:
    """用同位素衰减形状判断这个簇是真簇还是噪声巧合。

    ⚠️ 第一版有严重缺陷（2026-12-22 当天发现并重写）
    ------------------------------------------------
    第一版只按碳推 M+2，把「M+2 比预测高 3 倍」当成假簇。
    结果把真实数据里的含硫/含硅化合物全误杀了：

        m/z 248.9734  M+1=1.19%  M+2=3.36%
        → 第一版判：M+2 是预测值的 4513 倍，假簇
        → 实际：这是典型的含 1 个 S（34S 丰度 4.25%）或卤素的真簇

        实测 495.2974  M+1=32.5%  M+2=5.94%
        → 第一版判：可能含 S 但判定逻辑没考虑，误杀

    **教训：不能用「纯碳」这把尺子去量含杂原子的分子。**
    代谢组学里含硫（硫苷、含硫氨基酸、硫酸酯）、含硅（衍生化试剂、
    柱子流失）、含氯（氯代物）的化合物非常多，不能忽略。

    正确做法
    --------
    给定实测 M+1 和 M+2，**枚举可能的杂原子组合**（S/Si/Cl/Br 各 0-3 个），
    对每种组合反推需要的碳数，看能否同时解释 M+1 和 M+2。
    **只要存在一种合理组合能解释，就是真簇。**

    只有所有组合都解释不了，才判假。这样：
    - 纯 CHO 化合物：S/Si/Cl 都取 0，靠碳解释
    - 含硫化合物：S=1 时 M+2 天然高 4.25%，能解释
    - 二甲硅烷衍生化：Si 贡献 M+1 5.06% + M+2 3.1%，也能解释
    - 噪声凑的假簇：任何组合都对不上

    返回
    ----
    {"ok": bool, "n_carbon_est": float, "best_explanation": dict|None,
     "candidates": [...], "reasons": [str, ...]}
    """
    by = {i["label"]: i["rel"] for i in isotopes}
    r1 = by.get("M+1")
    if not r1 or r1 <= 0:
        return {
            "ok": False, "n_carbon_est": 0.0, "best_explanation": None,
            "candidates": [], "reasons": ["M+1 缺失，无法判断形状"],
        }

    obs_m2 = by.get("M+2")
    obs_m3 = by.get("M+3")

    # ---- 枚举杂原子组合，找能解释实测 M+1 / M+2 的 ----
    solutions = _explain_isotopes(r1, obs_m2 if obs_m2 is not None else 0.0)

    if not solutions:
        # 一种组合都解释不了
        n_c_only = r1 / _C13_PCT
        pred_m2_c_only = n_c_only * (n_c_only - 1) / 2 * _C13_ABUND ** 2 * 100
        reasons = [
            f"M+1={r1:.1f}%、M+2={obs_m2 or 0:.1f}%，"
            f"枚举了含 S/Si/Cl/Br 的各种组合，没有一种能同时解释这两个值"
        ]
        if obs_m2 is not None and pred_m2_c_only > 0:
            reasons.append(
                f"仅按 {n_c_only:.0f} 个碳推算 M+2 应为 {pred_m2_c_only:.1f}%，"
                f"实测 {obs_m2:.1f}%，偏差过大"
            )
        return {
            "ok": False, "n_carbon_est": n_c_only, "best_explanation": None,
            "candidates": [], "reasons": reasons,
        }

    # 取偏差最小的那个解释
    best = solutions[0]

    # ---- 硬判据：M+3 该出现却完全没有 → 假簇 ----
    # 这一条是最有力的证伪依据。理由：M+1 和 M+2 只是两个数，
    # 总能用某个杂原子组合凑出来（820.6012 那个噪声簇就被凑成 C47Cl1）；
    # 但 M+3 是第三个独立的数，凑不出就是凑不出。
    #
    # detect_floor 的意义：低于这个强度的峰在提取阶段就被 min_rel 砍了，
    # 看不见属正常，不能因此判假。所以要求预测值明显高于提取阈值。
    pred_m3 = best["pred_m3"]
    detect_floor = max(min_rel * 2.0, 0.8)
    m3_missing = (obs_m3 is None and pred_m3 > detect_floor)

    reasons: list[str] = []
    if m3_missing:
        reasons.append(
            f"按 {_fmt_comp(best)} 推算 M+3 应有 {pred_m3:.2f}%，"
            f"远超提取阈值 {min_rel}%，但完全没找到 —— 这不是真同位素簇"
        )

    # ---- 软提醒：M+1 高到不合理 ----
    if r1 > 65:
        reasons.append(
            f"M+1 高达 {r1:.1f}%，纯有机分子罕见，请确认这个峰是不是真的母峰"
        )

    ok = not m3_missing

    return {
        "ok": ok,
        "n_carbon_est": best["nC"],
        "best_explanation": best,
        "candidates": solutions[:3],
        "pred_m2": best["pred_m2"],
        "pred_m3": pred_m3,
        "obs_m2": obs_m2,
        "obs_m3": obs_m3,
        "m3_missing": m3_missing,
        "reasons": reasons,
    }


def _fmt_comp(e: dict) -> str:
    """把组成格式化成 C30O5S1 这种短串，用于提示文字。"""
    bits = [f"C{e['nC']:.0f}"]
    if e.get("nO"):
        bits.append(f"O{e['nO']}")
    for el, k in (("S", "nS"), ("Si", "nSi"), ("Cl", "nCl"), ("Br", "nBr")):
        if e.get(k):
            bits.append(f"{el}{e[k]}")
    return "".join(bits)


# 各元素对 M+1 / M+2 的贡献（%单位，单原子）
_M1_CONTRIB = {
    "C": 1.07,      # 13C
    "N": 0.37,      # 15N
    "O": 0.038,     # 17O
    "S": 0.79,      # 33S
    "Si": 5.06,     # 29Si
    "H": 0.0115,    # 2H（忽略不计，太小的）
}
_M2_CONTRIB = {
    "S": 4.25,      # 34S
    "Si": 3.10,     # 30Si
    "Cl": 32.5,     # 37Cl
    "Br": 97.0,     # 81Br
    "O": 0.20,      # 18O
}


def _explain_isotopes(obs_m1: float, obs_m2: float, tol_ratio: float = 0.45):
    """枚举元素组合，找能同时解释 M+1 和 M+2 的组成。

    ⚠️ 氧必须算进去（2026-12-22 第二次修正）
    ------------------------------------------
    第二版枚举了 S/Si/Cl/Br 但**漏了 O**，结果把含氧多的化合物全误杀：
        217.0032  M+1=6.39%  M+2=1.29%（基峰，I=2.1e7）
        → 第二版判：无法解释，假簇
        → 实际：6 个氧（18O 每个 0.205%）贡献 1.23% M+2，碳贡献 0.16%
                合计 1.39%，实测 1.29%，比值 0.93，完美吻合
    高含氧代谢物（有机酸、糖、磷酸酯、多酚）在代谢组学里极多，
    氧的 18O 对 M+2 的贡献绝对不能忽略。

    tol_ratio : M+2 的相对容差。0.45 表示实测可以在预测值的
                0.55~1.45 倍之间（实测受分辨率、共流出影响，波动大）

    返回按「先比杂原子数、再比拟合优度」排序的列表。
    """
    out = []
    for n_s in range(0, 4):
        for n_si in range(0, 3):
            for n_cl in range(0, 3):
                for n_br in range(0, 2):
                    # 卤素/硅对 M+2 的贡献是硬性的，先算掉
                    hard_m2 = (
                        n_s * _M2_CONTRIB["S"]
                        + n_si * _M2_CONTRIB["Si"]
                        + n_cl * _M2_CONTRIB["Cl"]
                        + n_br * _M2_CONTRIB["Br"]
                    )
                    if hard_m2 > obs_m2 * 1.6 + 0.5:
                        continue

                    fixed_m1 = n_s * _M1_CONTRIB["S"] + n_si * _M1_CONTRIB["Si"]

                    # 剩下的 M+1 由 碳 + 氧 分担，氧的取值要枚举
                    # 氧上限 26（代谢物里少见更多，磷酸酯/硫酸酯也在这里）
                    for n_o in range(0, 27):
                        o_m1 = n_o * _M1_CONTRIB["O"]
                        n_c = (obs_m1 - fixed_m1 - o_m1) / _M1_CONTRIB["C"]
                        if n_c < 0 or n_c > 120:
                            continue

                        o_m2 = n_o * _M2_CONTRIB["O"]
                        c_m2 = n_c * (n_c - 1) / 2 * _C13_ABUND ** 2 * 100
                        pred_m2 = hard_m2 + o_m2 + c_m2
                        if pred_m2 <= 0 or obs_m2 <= 0:
                            continue

                        ratio = obs_m2 / pred_m2
                        if not (1 - tol_ratio) <= ratio <= (1 + tol_ratio):
                            continue

                        pred_m3 = (
                            n_c * (n_c - 1) * (n_c - 2) / 6 * _C13_ABUND ** 3 * 100
                        )

                        # 化学合理性检查（Kind & Fiehn 思想的简化）
                        # 这个函数只判「形状可不可能」，但也不能容忍离谱组成：
                        # 18 个氧配 1 个碳（C1O17）这种"解释"虽然数学上拟合，
                        # 化学上毫无意义，不能拿它当证据说这簇是真的。
                        if n_c >= 1:
                            if n_o / max(n_c, 1.0) > 1.2:      # O/C 上限
                                continue
                        else:
                            # 没有碳还能有 10 个以上氧？不可能
                            if n_o > 3:
                                continue
                        if n_o > 2 and n_c < n_o * 0.4:        # 高氧必须配足够碳
                            continue

                        out.append({
                            "nC": round(n_c, 1),
                            "nO": n_o,
                            "nS": n_s,
                            "nSi": n_si,
                            "nCl": n_cl,
                            "nBr": n_br,
                            "pred_m1": obs_m1,
                            "pred_m2": pred_m2,
                            "pred_m3": pred_m3,
                            "fit": abs(1.0 - ratio),
                        })

    # 排序哲学：**奥卡姆剃刀，三级优先**
    #
    # 1. 先看 S/Si/Cl/Br 总数 —— 少的优先。能用碳氧解释就别扯硫硅。
    # 2. 再看氧数档位 —— 别为了拟合好一点就假设 14 个氧。
    #    18O 只有 0.205%，要凑 2.5% 的额外 M+2 需要 12 个氧，
    #    代谢物里除糖磷酸外极罕见。所以按档位分组，档内才比拟合。
    # 3. 最后比拟合优度。
    #
    # ⚠️ 踩过两个坑：
    # - 原来用 `fit + 0.08 * n_hetero`，0.08 太小，纯碳解（fit=0.15）
    #   输给含硅解（fit=0.02），549.3446 被解释成 C28Si1。
    # - 只按 (杂原子数, fit) 排，会导致 C32O14 这种荒谬解胜出
    #   （fit=0.02 vs 纯碳 fit=0.43）。加了氧档位才压住。
    #
    # 注意：这个函数只回答「形状上可不可能」，**不预测分子式**。
    # 真正的分子式由 core.enumerate_formulas() 负责。
    def _o_tier(n_o):
        if n_o <= 2:
            return 0
        if n_o <= 6:
            return 1
        if n_o <= 12:
            return 2
        return 3

    out.sort(key=lambda x: (
        x["nS"] + x["nSi"] + x["nCl"] + x["nBr"],
        _o_tier(x["nO"]),
        x["fit"],
    ))
    return out


def suggest_adducts(mz_list_with_rt: list[tuple[float, float, float]], rt_tol: float = 0.05):
    """从整张峰表里找同一化合物不同加合物的配对。

    参数
    ----
    mz_list_with_rt : [(m/z, RT, intensity), ...]
    rt_tol : RT 容差（分钟）

    返回
    ----
    [{"rt":.., "mz_a":.., "mz_b":.., "delta":.., "adduct_a":"[M+H]+", "adduct_b":"[M+Na]+", 
      "delta_theory":.., "ppm":..}, ...]

    原理
    ----
    不同加合物质量差是固定的：
      Na - H   = 21.98194
      NH4 - H  = 17.02655
      K - H    = 37.95588
      H 差值在负离子：FA-H vs -H = 46.00548
    同一 RT 出峰、质量差正好等于这些数的峰对，基本可以确定是同一个化合物的两个加合物。
    """
    from itertools import combinations

    DELTAS = [
        ("[M+H]+", "[M+Na]+", 22.98922 - 1.00728),
        ("[M+H]+", "[M+NH4]+", 18.03383 - 1.00728),
        ("[M+H]+", "[M+K]+", 38.96316 - 1.00728),
        ("[M-H]-", "[M+FA-H]-", 44.99820 - (-1.00728)),
    ]

    out = []
    pts = sorted(mz_list_with_rt, key=lambda p: p[1])
    for a, b in combinations(range(len(pts)), 2):
        mz_a, rt_a, it_a = pts[a]
        mz_b, rt_b, it_b = pts[b]
        if abs(rt_a - rt_b) > rt_tol:
            continue
        delta = abs(mz_b - mz_a)
        for ad_a, ad_b, d_theory in DELTAS:
            ppm = (delta - d_theory) / d_theory * 1e6
            if abs(ppm) <= 30:   # 加合物配对的容差要比单峰宽一些
                # 保证 mz_a < mz_b 时加合物顺序正确
                if mz_b > mz_a:
                    out.append({
                        "rt": (rt_a + rt_b) / 2,
                        "mz_a": mz_a, "mz_b": mz_b,
                        "delta": delta,
                        "adduct_a": ad_a, "adduct_b": ad_b,
                        "delta_theory": d_theory,
                        "ppm": ppm,
                    })
                break
    return out
