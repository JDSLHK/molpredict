"""污染峰判定：这个 m/z 是样品里的东西，还是背景里的脏东西。

为什么不能直接用「mz_size × RT跨度 > 4500」
==========================================
泰哥原来用的规则是从别的软件里带来的，它在原环境里能用，但**不能移植**，
而且拆开看会发现它在自己的数据上也不够准。

① 三个量同时绑定了仪器参数
   mz_size  = ±0.0007 内有多少个峰 → 正比于扫描速率。同一根柱子，
              扫描频率从 1.5 Hz 提到 5 Hz，这个数直接 ×3.3。
   RT_span  = RT 跨度 → 单位是分钟还是秒，差 60 倍。
   4500     = 阈值 → 它其实等于「约 4500 次扫描·分钟」，是特定
              梯度长度 + 特定扫描速率下的经验值。

   结果：换一台仪器、换一个梯度、甚至只是把 RT 单位从分钟改成秒，
   同一份数据、同一个峰的判定就会翻转。

② 它只数「有没有峰」，不看强弱
   2026-12-24 拿真实的 Blk_01_POS.raw 实测（842 张 MS1，9.49 min）：

       m/z        原式值    按 4500 判     实际
       149.0233    6738     污染          污染（邻苯二甲酸酐）✓
       279.1591    6624     污染          污染（DBP）✓
       391.2843    2125     Pass          污染（DEHP）✗ 漏了
       413.2662     667     Pass          污染（DEHP+Na）✗ 漏了
       179.0353    7991     污染          疑似真实峰 ✗ 误判

   391 是典型的增塑剂污染，却因为「不是每一张扫描都有峰」被判成 Pass；
   而 179 全程都有噪声级小峰，就被判成污染。
   **「有没有峰」在噪声面前毫无分辨力。**

改成什么
========
判据必须是**无量纲的比例**，且分母取自同一份数据自己量出来的量，
这样换仪器、换梯度都不会变。

物理上，污染峰和真实峰的区别是「什么时候有信号」：

    污染物  一直被离子化 → 整条梯度上信号都在，幅度比较平
    代谢物  某一段时间冲出来一个峰 → 只有峰顶附近强，其余接近基线

于是核心指标是「信号的**时间分布形态**」，不是峰的个数：

  med_ratio  全程强度中位数 / 最大强度
             污染：接近最大值（实测 40%~72%）
             真实：接近基线（实测 2%~4%）
             实测两类差 10 倍以上，这是最干净的单项指标。

  above10    有多少比例的扫描达到峰值的 10%
             污染 80%+，真实 12%~17%。分界很清楚。

  rt_frac    RT 覆盖度（有信号的区间 / 整条梯度）
             辅助判断：污染通常贯穿全梯度。

三个指标各自都不完美（391 这种间歇渗出的污染 med_ratio 只有 0），
所以用**加权打分**而不是单一阈值，并且把「干扰库是否命中」作为
独立的加分项 —— 形态可疑 + 身份对得上，才敢下结论。

  这就是泰哥说的：技术手段判断形态，库匹配判断身份，两条都满足
  才说「十有八九是污染物」。
"""

from __future__ import annotations

import numpy as np

# ── 打分权重（2026-12-24 用真实数据标定的，见 _calib4.py 的输出）──────
# 三个形态指标的权重之和 = 100 分。
# 权重分配依据：med_ratio 的两类分离度最高（10 倍），给最多分；
# above10 次之；rt_frac 只能排除明显不是的，给分最少。
_W_MED = 45          # 中位数/最大值
_W_ABOVE10 = 35      # >10% 峰顶的扫描占比
_W_RT = 20           # RT 覆盖度

# 各指标「完全像污染」和「完全不像」的边界值。
# 取实测两类数据的中点偏保守一侧 —— 宁可漏判也不要把真实峰冤枉成污染，
# 因为把真实代谢物说成污染物，后果比漏判严重得多。
_MED_FULL = 0.35     # ≥35% 视为完全像污染（实测污染 40~72%，真实 2~4%）
_MED_ZERO = 0.10     # ≤10% 视为完全不像

_ABOVE10_FULL = 0.60  # ≥60% 的扫描在 10% 峰顶以上（污染 80%+，真实 12~25%）
_ABOVE10_ZERO = 0.25

_RT_FULL = 0.85       # RT 覆盖 ≥85% 满分
_RT_ZERO = 0.40

# 判定门槛：形态分 ≥ 这个值才算「形态上像污染」
#
# 🚨 这两个门槛和下面的「没有基线抬升就封顶」是配套的（2026-12-24）
# ------------------------------------------------------------------
# 在真实样品 QC-1_POS 上扫了 40 个高强度峰，判成污染的 **0 个**，
# 但其中有 4 个落到 56~66 分被标成「可疑」：
#     140.0022   med 13.7%  >10% 59.5%   61 分
#     158.0128   med 15.9%  >10% 59.9%   66 分
#     181.0288   med 11.9%  >10% 58.1%   56 分
#     165.0513   med 12.7%  >10% 58.0%   58 分
# 它们确实是**真实样品里的峰**（只在 0.35 附近出现，不是全程平坦），
# 只是丰度高、峰形宽，所以 above10 高、覆盖度满。
#
# 这说明单纯靠「样本里的百分比」分不干净 —— 但判污染还要求
# **基线被整体抬起来了**（下面的 baseline_lifted）。这 4 个的
# med_ratio 只有 12~16%，后面几乎没有拖尾，所以不会被判污染。
#
# 所以这两个门槛只管「可疑」，真正定 pollute 还要过基线那一关。
_SCORE_STRONG = 65    # 明确像
_SCORE_WEAK = 45      # 有点像


def _ramp(x: float, lo: float, hi: float) -> float:
    """把 x 从 [lo, hi] 线性映射到 [0, 1]，超出范围截断。"""
    if hi <= lo:
        return 0.0
    return max(0.0, min(1.0, (x - lo) / (hi - lo)))


def eic_shape(eic: dict) -> dict:
    """从 EIC 算形态指标。全部无量纲，跨仪器可比。

    Args:
        eic: spectra.extract_eic() 的返回值

    Returns:
        dict，无信号时返回 {}。
    """
    pts = np.asarray(eic.get("points") or [], dtype=float)
    if pts.size == 0:
        return {}
    inten = pts[:, 1]
    n = len(inten)
    if n == 0 or inten.max() <= 0:
        return {}

    imax = float(inten.max())
    span = float(eic.get("rt_span") or 0.0)

    # ① 全程强度中位数 / 最大值
    #    关键：用**全部**扫描的中位数，不筛「有信号的」。
    #    筛了就等于预先假设它一直在，指标会失真。
    med_ratio = float(np.median(inten) / imax)

    # ② 有多少比例的扫描达到峰值的 10% 以上
    above10 = float((inten >= imax * 0.10).sum() / n)

    detect = float(eic.get("n_hit", 0)) / n

    # ③ RT 覆盖度
    # 🚨 别把「覆盖度」和「密度」混成一个数（2026-12-24 调查后修正）
    # --------------------------------------------------------
    # 覆盖度 rt_frac = (rt_max - rt_min) / 全程跨度，这个量**不看中间断没断**。
    # 实测两个反例：
    #     m/z 130.1568  只有 9.7% 的谱有信号，rt_frac 却是 98.1%
    #     m/z 200.0000  只有 4.3% 的谱有信号，rt_frac 却是 92.5%
    # 首尾各撞上一张有信号的谱，覆盖度就满了 —— 稀疏噪声冒充贯穿型污染。
    #
    # 但也不能简单地「覆盖度 × 命中率」：
    # 那样 391.2843（DEHP，真污染，命中率 29.5%）会从 90.3% 掉到 26.6%，
    # 把间歇渗出型污染和随机噪声一起否掉。
    #
    # 这两类的区别不在「有多少张有信号」，而在**空间结构**：
    #     间歇渗出  连续的一大段区间里时断时续（391：0.9~9.5 min 都有）
    #     随机噪声  零散点，没有连续区间（200：随便哪都有几张）
    #
    # 所以拆成两个独立指标、两个独立门槛，各自说各自的事：
    #     rt_frac      只回答「最远的两张隔多远」
    #     detect_rate  只回答「有多少张真有信号」
    rt_frac = 0.0
    if span > 0 and eic.get("n_hit"):
        rt_frac = (float(eic["rt_max"]) - float(eic["rt_min"])) / span

    # ④ 峰顶出现的相对位置（0=死体积/梯度起始，1=梯度末尾）
    #    🚨 为什么需要这个（2026-12-24 调查发现）
    #    ------------------------------------
    # 抽样 60 个峰，**10 个的峰顶在 pos<0.08（0.02~0.19 min）**：
    #       179.0352  峰顶 2.59e8 @ 0.02 min
    #       182.9851  峰顶 7.47e8 @ 0.19 min
    #       110.0203  峰顶 3.22e8 @ 0.19 min
    #       154.9901  峰顶 2.70e8 @ 0.19 min
    #   这些峰强度很大但中位数极低，形态上被判成「真实峰」——
    #   可它们在死体积就冲顶了，**根本没在柱子上保留**。
    #   那不是样品成分，是进样溶剂/流动相里带来的东西。
    #   这是第三类，和「背景污染」「样品成分」都不同，必须单独说。
    peak_pos = 0.0
    if span > 0:
        peak_pos = (float(eic.get("rt_at_max", 0.0))
                    - float(eic.get("rt_first", 0.0))) / span
        peak_pos = max(0.0, min(1.0, peak_pos))

    return {
        "med_ratio": med_ratio,
        "above10": above10,
        "rt_frac": rt_frac,
        "detect_rate": detect,
        "peak_pos": peak_pos,
        "imax": imax,
        "n_scans": n,
    }


def shape_score(shape: dict) -> tuple[float, list[str]]:
    """把形态指标折算成 0~100 的「像污染程度」。

    Returns: (分数, 说明列表)

    ⚠️ 说明列表是**给人读的**，不是打分的中间量期刊（2026-12-24 复查）
    -----------------------------------------------------------------
    第一版直接把指标原样吐出来：
        「全程信号中位数为峰值的 83.3%（幅度平稳、几乎不衰减）」
        「100% 的扫描达到峰顶 10% 以上」
    这两句在界面上毫无用处 —— 用户不知道 83.3% 算高还是算低，
    也不知道「10% 以上」这个门槛是怎么来的。那是打分公式的内部细节。

    所以：parts 只写**结论性**的话，数字留在 shape 里给需要的人看。
    每条都要能回答「所以呢？」：
        「整条梯度上一直有信号，最高和最低只差一点点」
        「不是某一小段时间冲出来的峰」
    """
    if not shape:
        return 0.0, []

    parts = []
    score = 0.0

    s_med = _ramp(shape["med_ratio"], _MED_ZERO, _MED_FULL)
    score += _W_MED * s_med
    # ⚠️ 这三句必须互斥且都能对上数据（2026-12-24 复查）
    # ------------------------------------------------
    # 第一版在 s_med 中间档写的是「整条梯度上一直有信号，但幅度有起伏」，
    # 在低档写「除了局部，大部分时间的信号都很低」。
    # 但 med_ratio=0.17 时 s_med≈0.28 落到低档，同时 above10=61%
    # 又会命中「绝大多数扫描都有相当强度」—— 两句直接打架。
    #
    # med_ratio 低 = 中位数低，意思是「大部分扫描的强度不高」。
    # 这句话本身没错，但要说清它和「above10 高」为什么不矛盾：
    # 一个宽峰有 40% 扫描在高位，但中位数（第 50 百分位）仍在低位。
    # 所以这里只在确实很低时提它，并且给出量化，避免读者自行脑补。
    if s_med >= 0.66:
        parts.append("整条梯度上一直有可观强度的信号，幅度平稳、几乎不衰减 —— "
                     "这是背景离子被持续离子化的典型样子。")
    elif s_med >= 0.33:
        parts.append("整条梯度上一直有信号，但幅度有起伏、整体在衰减。")
    elif shape["med_ratio"] < 0.05:
        parts.append("大部分扫描里，它的强度接近基线。")

    s_a10 = _ramp(shape["above10"], _ABOVE10_ZERO, _ABOVE10_FULL)
    score += _W_ABOVE10 * s_a10
    # 🚨 above10 高有两种完全不同的原因（2026-12-24 QC 数据发现）
    # ------------------------------------------------------
    # ① 污染：高强度扫描铺满全程，没有"峰"这个东西
    # ② 宽峰：真实代谢物峰顶那一大片都超过 10% 阈值
    #
    # 光看这个数分不出来。区别在「有没有峰形」：宽峰只在一段区间里高，
    # 之前之后都是基线；污染是从头到尾都高。
    #
    # 所以：如果中位数低（说明大部分时间其实在基线），
    # above10 高只是"峰比较宽"，不能当作污染证据 —— 不说为好。
    if s_a10 >= 0.66 and shape["med_ratio"] >= 0.25:
        parts.append("绝大多数扫描里它都有相当强度，不是某一小段时间"
                     "冲出来的峰 —— 真实代谢物洗脱时更像一个尖峰。")
    elif s_a10 < 0.33:
        parts.append("只有少数扫描里它比较强，大部分时间接近基线。")

    s_rt = _ramp(shape["rt_frac"], _RT_ZERO, _RT_FULL)
    score += _W_RT * s_rt
    # 🚨 别只说「横跨整条梯度」（2026-12-24 看渲染图发现）
    # ------------------------------------------------
    # 391.2843（DEHP）命中率只有 29.5%，但 rt_frac 是 90.3%，
    # 于是这句会写成「信号横跨了几乎整条梯度」—— 听起来像很稳定的信号，
    # 而真相是「散的到处都是，但多数时候根本没有」。
    # 而且「间歇渗出」那一支自己已经说了「横跨 96% 的梯度」，重复。
    #
    # 三段分档，各自对应完全不同的物理情形：
    #   rt 高 + 命中率高 + 中位数高  → 真的全程都有（污染）
    #   rt 高 + 其余                 → 最远两张隔得远，中间未必连续
    #   rt 低                        → 只在一段时间内出现（正常峰）
    if s_rt >= 0.66 and shape["detect_rate"] >= 0.60 \
            and shape["med_ratio"] >= 0.25:
        parts.append("信号横跨了几乎整条梯度。")
    elif s_rt < 0.40:
        parts.append("信号只出现在部分时间段，不是贯穿全程。")

    return round(score, 1), parts


def judge(eic: dict, hits: list[dict] | None = None) -> dict:
    """综合判定一个 m/z 是不是污染峰。

    Args:
        eic:  spectra.extract_eic() 的结果
        hits: contaminant.match_mz() 的结果（库命中的条目），可为空

    Returns:
        {
          "verdict": "pollute" | "suspect" | "early" | "pass",
          "score": 形态分 0~100,
          "confidence": "high" | "medium" | "low",
          "reasons": [给人看的解释...],
          "shape": 形态指标,
          "lib_hit": 库命中的主条目（dict 或 None）,
        }

    ⚠️ verdict 为什么是四档而不是两档（2026-12-24）
    --------------------------------------------
       pollute —— 形态像污染，且库能对上（或形态极其明确）
       suspect —— 形态可疑但库对不上，或有库命中但形态不明显
       early   —— 峰顶在死体积，可能没在柱上保留（不是脏，是位置不对）
       pass    —— 形态就是正常色谱峰

       不设「污染/非污染」二元判断，是因为**证据强度本来就分档**。
       把可疑的说成确定的，比说不知道更糟。

       early 这一档单独存在，是因为把「溶剂峰」判成「样品成分」
       同样会误导人 —— 用户会去查这个化合物，而它其实来自进样瓶。
       但也绝不能说它是"污染"：背景污染贯穿全梯度，它只在开头。
    """
    hits = hits or []
    shape = eic_shape(eic)
    reasons: list[str] = []

    if not shape:
        return {
            "verdict": "pass",
            "score": 0.0,
            "confidence": "low",
            "reasons": ["这个 m/z 在这个文件里没有信号。"],
            "shape": {},
            "lib_hit": None,
        }

    score, parts = shape_score(shape)
    reasons.extend(parts)

    primary = hits[0] if hits else None
    lib_ok = bool(hits)

    # ── 硬条件：基线必须真的被抬起来了（2026-12-24 QC 数据加）──────
    # 🚨 为什么光看「百分比为主」不够
    # ----------------------------
    # 在真实样品 QC-1_POS 上，有真实峰是这样的：
    #     m/z 158.0128  med 15.9%  above10 59.9%  rt 100%
    #     m/z 181.0288  med 11.9%  above10 58.1%  rt 100%
    # 它们的 above10 和 rt 都很高 —— 因为真实峰的峰顶附近本来就宽，
    # 100 张扫描里有 59 张在峰顶 10% 以上很正常。
    #
    # 但污染有一件真实峰绝不会做的事：**在峰的后面拖着一条长的平台**。
    # 真实峰从峰顶落下去就没了；污染是从头到尾一直有。
    #
    # 「中位数」正好能量这件事：真实峰 90% 的扫描接近基线，
    # 中位数就被拉到 2~16%；污染一半以上的扫描都有可观强度，中位数上 40%。
    #
    # 🚨 两条路的区别（2026-12-24 第二次修）
    # ----------------------------------
    # 第一版写的是 `med >= 0.25 or detect_rate >= 0.70`，
    # 想给「间歇渗出型」（391 DEHP，中位数 0）留条路。
    # 但在 QC 上试出来：那 4 个真实峰命中率是 75~82%，也走了这条路。
    #
    # 区别在于这两类「命中率高」长得完全不同：
    #     间歇渗出   有信号的扫描强度忽高忽低，多数时候贴近 0
    #                 → med_ratio ≈ 0，但 detect_rate 高
    #     宽的真实峰 有信号的扫描强度都在中高位（峰顶那一大片）
    #                 → med_ratio 10~16%，detect_rate 也高
    # 所以「高命中率」这条路必须配上「中位数确实很低」，
    # 否则它就变成了给宽峰开后门。
    baseline_lifted = shape["med_ratio"] >= 0.25
    spread_out = (shape["detect_rate"] >= 0.70
                  and shape["med_ratio"] < 0.05
                  and shape["rt_frac"] >= 0.75)

    # 形态分级
    if score >= _SCORE_STRONG:
        shape_level = "strong"
    elif score >= _SCORE_WEAK:
        shape_level = "weak"
    else:
        shape_level = "none"

    # 🚨 没有基线抬升，形态分再高也只到「可疑」（2026-12-24）
    # ------------------------------------------------
    # 这一道是防误报的闸门。QC-1_POS 实测有真实峰跑到 66 分
    # （med 15.9% / above10 59.9% / rt 100%），形态分够高，
    # 但它后面没有拖尾 —— 峰落了就是基线，不是污染。
    #
    # 形态分是「像不像」的连续量，基线抬升是「是不是」的门槛。
    # 前者可以给分，后者不给就一票否决降级。
    if shape_level in ("strong", "weak") and not (baseline_lifted
                                                   or spread_out):
        shape_level = "weak" if shape_level == "strong" else "none"

    # ── 补充规则：间歇渗出型污染（2026-12-24 实测发现）──────────────
    # 🚨 为什么需要这条
    # ----------------
    # 391.2843（DEHP）实测：命中率只有 29.5%，中位数因此是 0
    # → med_ratio = 0，形态分离不了，被判成「真实峰」。
    #
    # 但它的 RT 覆盖 90.3% —— 从 0.9 min 到 9.5 min 一直有，只是时断时续。
    # 这是因为增塑剂从管路里**缓慢持续渗出**，不是一次性冲出来：
    # 泵的脉动、梯度变化会让渗出速率起伏，于是信号时高时低（甚至降到 0）。
    #
    # 真实代谢物不会这样：洗脱走的是一段连续区间，中间不会断掉又回来。
    # 所以「RT 覆盖极广」本身就是一个独立于强度的判据。
    #
    # 阈值取 0.75：实测污染 391 是 0.903、413 是 0.670；
    # 真实峰（179/182/200/116）也是 100% —— 所以这不单独定案，
    # 只在「库命中」时作为把 pass 提成 suspect 的理由。
    #
    # 🚨 两个条件缺一不可（2026-12-24 修正）
    # ------------------------------------
    # 原来只看 rt_frac >= 0.75，结果 m/z 200.0000（随机噪声，
    # 只有 4.3% 的谱有信号）因为首尾各撞上一张，rt_frac 到了 92.5%，
    # 一旦库里恰好有这个质量数就会被说成「间歇渗出型污染」。
    #
    # 加上命中率门槛就分开了：
    #   391.2843（间歇渗出，真污染）  rt 90.3% / 命中 29.5%  → 成立
    #   200.0000（随机噪声）          rt 92.5% / 命中  4.3%  → 否掉
    # 门槛取 0.10：391 是 29.5%，噪声在 5% 以下，中间留一倍余量。
    widespread = (shape["rt_frac"] >= 0.75
                  and shape["detect_rate"] >= 0.10)

    # ── 第三类：死体积峰（2026-12-24 调查后新增）──────────────────
    # 🚨 为什么必须单列一类
    # ----------------
    # 抽样 60 个峰，10 个的峰顶落在 RT<0.19 min（pos<0.08）：
    #     179.0352  峰顶 2.59e8 @ 0.02 min
    #     182.9851  峰顶 7.47e8 @ 0.19 min
    #     110.0203  峰顶 3.22e8 @ 0.19 min
    # 这些峰形态上「像真实峰」（中位数低、峰顶尖锐），
    # 但它们**根本没在柱子上保留**，随死体积一起冲出来 ——
    # 那是进样溶剂或流动相里带进来的东西。
    #
    # 判成「样品成分」是错的，判成「背景污染」也是错的：
    # 背景污染是贯穿全梯度的，它只出现在开头。
    # 所以给它一个自己的名字，并如实说「查方法空白 / 溶剂空白」。
    #
    # 🚨 四个条件缺一不可（2026-12-24 被测试打回两次后的定稿）
    # ------------------------------------------------
    # 第一版只写 `pos < 0.08 and detect_rate >= 0.30`，三条老测试全翻车：
    # 造出来的「全程平稳污染」数据里强度带 ±20% 抖动，最高点碰巧落在
    # 第 1~2 张扫描上，pos 就是 0.01，于是被判成死体积峰。
    #
    # 这说明「贯穿全程的基线抬升」和「死体积峰」在形态上**不互斥** ——
    # 只要基线抬升的最高点恰好在开头，两个条件同时成立。物理上它们
    # 截然不同，所以要用强度指标区分：
    #     背景污染    整条梯度都有相当强度的信号   med_ratio 高（实测 40%/57.6%）
    #     死体积峰    只在开头冲一下，之后很低     med_ratio 低（实测 3.5%/4.0%）
    # → 加 med_ratio < 0.12，隔一个数量级，安全。
    #
    # 第二版仍有一条间歇渗出型测试失败：它的信号强度**处处相等**，
    # 所以「峰顶」落在哪张扫描纯属巧合（造数据时是第 1 张，pos=0.01）。
    # 对这类信号，peak_pos 这个指标根本没有意义。
    #
    # 真正的区别在命中率：
    #     死体积峰    后面还有基线水平的信号，几乎每张扫描都测得到
    #                 （实测 179/182 都是 842/842 = 100%）
    #     间歇渗出    一半以上的扫描完全没信号（391 实测 29.5%）
    # → 把 detect_rate 门槛从 0.30 提到 0.50（「至少一半扫描有信号」）。
    #
    # 这也顺带挡掉了稀疏噪声（实测 m/z 200.0000 只有 4.3%）。
    dead_volume = (shape["peak_pos"] < 0.08
                   and shape["detect_rate"] >= 0.50
                   and shape["med_ratio"] < 0.12)

    if dead_volume:
        verdict, conf = "early", "medium"
        # ⚠️ 别写「RT 0% 的位置」：百分比对做 LC 的人不直观，
        # 他们脑子里是分钟数。有 rt_at_max 就直接给分钟。
        rt_peak = eic.get("rt_at_max")
        rt_first = eic.get("rt_first")
        rt_last = eic.get("rt_last")
        if rt_peak is not None and rt_first is not None and rt_last is not None:
            where = (f"峰顶在 {float(rt_peak):.2f} min"
                     f"（整条梯度 {float(rt_first):.2f}–{float(rt_last):.2f} min"
                     f" 的最开头）")
        else:
            where = f"峰顶在整条梯度最开头（{shape['peak_pos']*100:.0f}% 处）"

        # 🚨 这一类不要形态指标（2026-12-24 看渲染图发现）
        # --------------------------------------------
        # shape_score 产出的那些话是为「基线抬升型污染」写的，
        # 套在死体积峰上会变成无用的噪声：
        #     「除了局部，大部分时间的信号都很低」
        #     「信号横跨了几乎整条梯度」
        # 而且它们把位置证据和「查空白」的建议挤到了后面 ——
        # reasons[:3] 只显示三条，最该看的一句反而显示不出来。
        #
        # 决定「是不是死体积峰」的是位置，不是形态分。
        # 所以这一支把形态说明整段丢掉，只留位置 + 归属 + 下一步。
        reasons = [
            f"这个峰的{where}，几乎随死体积一起流出 —— "
            "它可能没有在色谱柱上保留。"
        ]
        if lib_ok:
            reasons.append(
                f"m/z 还对上了干扰库里的「{primary.get('name', '')}」。")
        reasons.append(
            "这类峰常见于进样溶剂、流动相或进样阀残留，"
            "不是样品本身的成分。建议查一张溶剂空白 / 方法空白："
            "如果空白的同一个 RT 位置也有这个峰，就能确认。")
        shape_level = "dead"
    elif shape_level == "strong" and lib_ok:
        verdict, conf = "pollute", "high"
        reasons.insert(0, "形态像背景污染，且和干扰库里已知污染物对得上。")
    elif shape_level == "strong" and not lib_ok:
        verdict, conf = "suspect", "medium"
        reasons.insert(0, "形态很像背景污染，但库里没有匹配的已知污染物 —— "
                          "可能是库外的污染，也可能是基线抬高的真实峰。")
    elif shape_level == "weak" and lib_ok:
        verdict, conf = "suspect", "medium"
        reasons.insert(0, "形态不太像典型污染，但 m/z 对上了已知污染物。"
                          "如果是低丰度污染物或间歇性渗漏，这是正常的。")
    elif shape_level == "weak" and not lib_ok:
        verdict, conf = "suspect", "low"
        reasons.insert(0, "证据不足：形态有点可疑，库里也没有对应条目。")
    elif lib_ok and widespread:
        # 形态分离不出（信号时断时续），但库命中 + 横跨整个梯度
        verdict, conf = "suspect", "medium"
        # 🚨 这一支也要把形态说明整段丢掉（2026-12-24 看渲染图发现）
        # ------------------------------------------------------
        # 形态分是为「基线抬升型污染」写的，套在间歇渗出上会自相矛盾：
        #     「信号时断时续，但横跨 96% 的梯度」  ← 位置
        #     「除了局部，大部分时间的信号都很低」  ← 形态
        # 两句说的是不同的指标，拼在一起读像在自我否定。
        # 这里位置证据和库命中是主角，形态细节对用户没有增量信息。
        reasons = [
            "这个峰的信号时断时续，但横跨了 "
            f"{shape['rt_frac']*100:.0f}% 的梯度，"
            f"而且只有 {shape['detect_rate']*100:.0f}% 的扫描能测到它，"
            "m/z 还对上了已知污染物。"
            "增塑剂这类物质是从管路里缓慢渗出的，信号本来就会起伏 —— "
            "不像代谢物那样只在某一小段时间冲出来。",
            "这类污染无法靠「峰形」排除，建议直接看空白进样里有没有同一个峰。",
        ]
    else:
        # 形态不像污染：即便库里有同 m/z 的条目，也更可能只是巧合
        #
        # ⚠️ 措辞必须和实测数据对得上（2026-12-24 复查）
        # --------------------------------------------
        # 原来无库命中时写的是「信号集中在窄时间窗内，是正常色谱峰的样子」，
        # 但 179.0353 实测是 842/842 张都有信号、RT 覆盖全程 ——
        # 它只是强度低（中位数 3.5%），根本不是「集中在窄时间窗」。
        # 那种写法等于在界面上说一句数据不支持的话。
        #
        # 现在按实测形态分两种说法：
        #   覆盖窄 + 有明确峰顶 → 真像色谱峰
        #   覆盖广但幅度低       → 低强度背景信号，够不上污染
        if lib_ok:
            verdict, conf = "pass", "medium"
            reasons = [
                "m/z 和某个已知污染物相同，但这个峰有清晰的色谱形状"
                "（只在峰顶附近强），更像样品里的真实成分 —— 同 m/z 是巧合。",
            ]
        elif shape["rt_frac"] < 0.60:
            verdict, conf = "pass", "medium"
            # 形态说明里已经有「信号只出现在部分时间段」这句，
            # 再加一句就更啰嗦了。这里只留结论。
            reasons = [
                "信号集中在一段较窄的时间里、有明显峰顶，"
                "是正常色谱峰的样子。",
            ]
        else:
            verdict, conf = "pass", "low"
            reasons = [
                f"信号一直有一点（覆盖 {shape['rt_frac']*100:.0f}% 的梯度），"
                f"但幅度很低（中位数只有峰顶的 "
                f"{shape['med_ratio']*100:.1f}%），够不上背景污染的典型形态。",
                "低强度不等于干净：如果你担心它，最直接的办法还是比对空白进样。",
            ]

    return {
        "verdict": verdict,
        "score": score,
        "confidence": conf,
        "reasons": reasons,
        "shape": shape,
        # ⚠️ lib_hit 不因为判定为 pass 就清空（2026-12-24 修）
        # 原来写了 `primary = None if verdict == "pass" else primary`，
        # 结果 391.2843（DEHP）被判 pass 时，界面上连「这个 m/z 和
        # DEHP 同质量数」都不显示了 —— 用户就失去了自己判断的依据。
        # 判定是 program 的意见，库命中是事实，事实不该被意见盖掉。
        "lib_hit": primary,
        "lib_all": hits,
    }


VERDICT_TEXT = {
    "pollute": "疑似背景污染",
    "suspect": "可疑",
    "early": "可能是溶剂/死体积峰",
    "pass": "像是真实峰",
}


def verdict_label(verdict: str) -> str:
    return VERDICT_TEXT.get(verdict, verdict)


# ── 完整诊断：把三个证据源串起来（2026-12-24）─────────────────────────
def diagnose(path: str, mz: float, tol_da: float = 0.0007,
             tol_ppm: float = 10.0, mode: str = "POS",
             include_peptide: bool = False,
             progress=None) -> dict:
    """对一个 m/z 做污染诊断。这是界面唯一需要调的入口。

    三路证据
    --------
      ① EIC 形态  —— 信号在时间上怎么分布（自己量，不依赖库）
      ② 库匹配     —— 这个 m/z 是否对应已知污染物（依赖库）
      ③ 等差系列   —— 附近是否有一串等间隔峰（聚合物污染的硬证据）

    ①②组合出主判定（见 judge()），③ 作为加码证据：
    如果识别出 PEG/PPG 这类系列，即使形态不明显、库里没命中，
    也足以把结论往「污染」方向推 —— 因为「一串间隔 44 的峰」
    在真实样品里几乎不可能是巧合。

    Args:
        path:      质谱文件（.raw / .mzXML / .mzML）
        mz:        目标 m/z
        tol_da:    EIC 提取的 m/z 容差
        tol_ppm:   库匹配的 ppm 容差
        mode:      "POS" / "NEG"，决定库里查哪一半
        include_peptide: 是否把肽段类也算进库命中（默认不算）

    Returns:
        judge() 的返回值，额外加：
          "series": 识别出的等差系列
          "eic":    EIC 摘要（供界面画图）
    """
    import contaminant
    import spectra

    if progress:
        progress(None, f"正在提取 m/z {mz:.4f} 的色谱图…")

    eic = spectra.extract_eic(path, mz, tol_da=tol_da)

    # ② 库匹配
    kinds = ("small", "polymer") if not include_peptide else \
            ("small", "polymer", "peptide")
    hits = contaminant.match_mz(mz, tol_ppm=tol_ppm, mode=mode,
                                include=kinds, limit=30)

    # ③ 等差系列：需要「同一份数据里还有哪些峰」。
    #    从 EIC 里拿不到全部峰，得从 MS1 索引里抽。
    if progress:
        progress(None, "正在检查等差系列…")
    series = []
    try:
        series = _detect_series_near(path, mz, target_hit=eic)
    except Exception:
        series = []

    result = judge(eic, hits)

    # 系列证据加码
    if series:
        delta = series[0]["delta"]
        origin = series[0]["origin"]
        n = series[0]["n"]
        result["series"] = series
        # 这个 m/z 本身是否在系列里
        in_series = any(
            abs(m - mz) <= max(tol_da * 2, 0.01)
            for s in series for m in s["members"])
        if in_series and result["verdict"] != "pollute":
            # 「一串间隔固定」是硬证据，往上提一档
            if result["verdict"] == "pass" and n >= 4:
                result["verdict"] = "suspect"
                result["confidence"] = "medium"
            result["reasons"].insert(
                0,
                f"这个 m/z 属于一串间隔 {delta:.4f} 的峰（{n} 个），"
                f"对应{_series_name(delta, origin)}。"
                f"聚合物的等差系列几乎不可能是巧合。")
        elif result["verdict"] == "pollute":
            result["reasons"].insert(
                0, f"附近还有一串间隔 {delta:.4f} 的峰（{n} 个），"
                   f"对应{_series_name(delta, origin)}。")
    else:
        result["series"] = []

    result["eic"] = {
        "n_scans": eic["n_scans"],
        "n_hit": eic["n_hit"],
        "rt_min": round(eic["rt_min"], 3),
        "rt_max": round(eic["rt_max"], 3),
        "rt_span": round(eic["rt_span"], 3),
        "int_max": eic["int_max"],
        "rt_at_max": round(eic["rt_at_max"], 3),
        "tol_da": tol_da,
    }
    result["mz"] = mz
    return result


# 常见重复单元的中文说法（界面上写「PEG 系列」比写
# "-[C2H4O]-; polyethylene glycol..." 好读得多）
_SERIES_NAMES = {
    44.02621: "PEG（聚乙二醇）系列",
    58.04187: "PPG（聚丙二醇）系列",
    74.01879: "聚硅氧烷（柱流失）系列",
    41.02655: "乙腈簇合物系列",
    32.02622: "甲醇簇合物系列",
    18.01057: "水簇合物系列",
    28.03130: "C2H4 同系物系列",
    14.01565: "CH2 同系物系列",
    162.05283: "多糖系列",
    226.16813: "尼龙 66 环状寡聚体系列",
}


def _series_name(delta: float, origin: str = "") -> str:
    for d, name in _SERIES_NAMES.items():
        if abs(delta - d) < 0.005:
            return name
    return (origin[:40] + "…") if len(origin) > 40 else (origin or "未知系列")


def _detect_series_near(path: str, mz: float, target_hit: dict | None = None):
    """从整份 MS1 里抽「背景嫌疑峰」，找等差系列。

    ⚠️ 只抽「出现在 30% 以上扫描里、强度高于 1e4」的峰。
       真实代谢物峰只在一小段时间出现，抽不进来 —— 这正好，
       我们找的就是「一直存在的东西」之间的关系。
    """
    import contaminant
    import spectra
    from collections import Counter

    idx = spectra.get_ms1_index(path)
    if not idx:
        return []

    n = len(idx)
    cnt = Counter()
    for s in idx:
        mzs = s["mz"]
        ints = s["intensity"]
        if len(mzs) == 0:
            continue
        for m, v in zip(mzs, ints):
            if v > 1e4:
                cnt[round(float(m), 4)] += 1

    thr = max(0.3, 3.0 / max(n, 1))
    bg = [m for m, c in cnt.items() if c / n >= thr]
    if len(bg) < 4:
        return []
    return contaminant.find_series(bg, tol_da=0.02, min_members=4)


# ── 阈值自检：确认判定规则没被改坏 ──────────────────────────────────
def _selftest() -> str:
    """自检用：造几个 EIC 形状，确认判定逻辑分得开。

    这个自检不依赖外部文件，纯造数据 —— 保证在任何机器上都能跑。
    """
    def make_eic(points):
        return {
            "points": points, "n_scans": len(points),
            "n_hit": sum(1 for _, v in points if v > 0),
            "rt_min": min((rt for rt, v in points if v > 0), default=0),
            "rt_max": max((rt for rt, v in points if v > 0), default=0),
            "rt_span": 10.0, "int_max": max((v for _, v in points), default=0),
            "rt_at_max": 5.0,
        }

    # 污染型：全程强度都差不多
    pollute_pts = [(i * 0.1, 1e5 * (0.8 + 0.2 * (i % 3))) for i in range(100)]
    # 真实型：中间一个尖峰，两侧接近零
    real_pts = [(i * 0.1, 1e6 * max(0.0, 1 - abs(i - 50) / 8.0))
                for i in range(100)]

    r1 = judge(make_eic(pollute_pts), hits=[{"name": "test"}])
    r2 = judge(make_eic(real_pts), hits=[])

    if r1["verdict"] != "pollute":
        raise RuntimeError(
            f"污染型 EIC 没被判成污染（得到 {r1['verdict']}，"
            f"分数 {r1['score']}）")
    if r2["verdict"] != "pass":
        raise RuntimeError(
            f"真实型 EIC 没被判成真实峰（得到 {r2['verdict']}，"
            f"分数 {r2['score']}）")
    return (f"污染型 {r1['score']:.0f} 分判污染；"
            f"真实型 {r2['score']:.0f} 分判真实")

