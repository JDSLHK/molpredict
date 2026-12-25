# -*- coding: utf-8 -*-
"""从 spectra.py 抽出来的 EIC 提取函数（2026-12-25 剥离时留存）

原位置：spectra.py 第 928 行起，紧跟 find_mz_spectrum() 之后。

为什么剥离
==========
它的唯一用途是给污染诊断提供「这个 m/z 在整条梯度上怎么分布」，
app.py 从未调用过它（grep extract_eic 在 app.py 里 0 次命中）。
留着会让后来看代码的人以为 MolPredict 还有背景判断功能。

做「峰质量判断 / 污染峰识别」那个独立软件时，这是现成的底层件：
一次扫完所有 MS1，返回逐张谱的 (rt, intensity)，rt_span 用的是
**整个梯度**长度而非命中跨度 —— 这个设计点很容易写错，直接拿走即可。

依赖：spectra.get_ms1_index()、spectra.SpectrumUnavailableError
"""

# ── EIC 提取：判断一个 m/z 是不是污染峰的基础（2026-12-24）──────────
def extract_eic(path: str, mz: float, tol_da: float = 0.0007,
                min_intensity: float = 0.0) -> dict:
    """扫全文件的 MS1，把这个 m/z 在每张谱里的强度抽出来，形成 EIC。

    🚨 为什么需要这个（2026-12-24）
    ------------------------------
    泰哥给的污染物判定规则是「在 ±0.0007 的窄窗口里统计峰数、看 RT 跨度」。
    要判断一个 m/z 是不是背景污染，必须先能回答：「这个 m/z 在全梯度上
    是怎么分布的」—— 是只在一小段时间出一两个尖峰（真实代谢物），
    还是从头到尾持续存在（污染）。

    这和 find_mz_spectrum() 是**两个不同的问题**：
      前者问「这个 m/z 最强的那一针长什么样」，
      后者问「这个 m/z 在整条时间轴上怎么变」。
    前者取一张谱，后者必须扫全部。

    Returns:
        {
          "mz": 目标 m/z,
          "tol_da": 容差,
          "points": [(rt, intensity), ...],   每张 MS1 一个点，按 RT 升序
          "n_scans": MS1 总谱数,
          "n_hit": 强度 > 0 的谱数,
          "rt_min": 首个命中谱的 RT,
          "rt_max": 最后一个命中谱的 RT,
          "rt_span": 全梯度 RT 跨度（不是命中跨度，见下）,
          "int_max": 最大强度,
          "rt_at_max": 最大强度所在的 RT,
        }

    ⚠️ rt_span 是**整个梯度**的跨度，不是命中点的跨度。
       判定「是否贯穿全梯度」时，分母必须是整条梯度长度，
       否则一个只在中段出现的峰会被误判成「跨度很大」。
    """
    import bisect
    import numpy as np

    idx = get_ms1_index(path)
    if not idx:
        raise SpectrumUnavailableError("这个文件里没有 MS1 谱。")

    points: list[tuple[float, float]] = []
    hit_rts: list[float] = []
    int_max = 0.0
    rt_at_max = 0.0

    for s in idx:
        mzs = s["mz"]
        ints = s["intensity"]
        rt = float(s["rt"])
        if len(mzs) == 0:
            points.append((rt, 0.0))
            continue

        i = bisect.bisect_left(mzs, mz)
        # 和 find_mz_spectrum 一样：容差窗口内的峰都看，取最强的那个。
        # 窄容差（0.0007）时窗口通常只覆盖 1~2 个峰位，但质量轴有漂移，
        # 多查两个位置成本可忽略、能防止漏掉真实峰。
        best = 0.0
        for j in range(max(0, i - 2), min(len(mzs), i + 3)):
            if abs(float(mzs[j]) - mz) <= tol_da:
                v = float(ints[j])
                if v > best:
                    best = v
        if best < min_intensity:
            best = 0.0
        points.append((rt, best))
        if best > 0:
            hit_rts.append(rt)
            if best > int_max:
                int_max = best
                rt_at_max = rt

    all_rts = [float(s["rt"]) for s in idx]
    return {
        "mz": mz,
        "tol_da": tol_da,
        "points": points,
        "n_scans": len(idx),
        "n_hit": len(hit_rts),
        "rt_min": min(hit_rts) if hit_rts else 0.0,
        "rt_max": max(hit_rts) if hit_rts else 0.0,
        "rt_span": (max(all_rts) - min(all_rts)) if all_rts else 0.0,
        "rt_first": min(all_rts) if all_rts else 0.0,
        "rt_last": max(all_rts) if all_rts else 0.0,
        "int_max": int_max,
        "rt_at_max": rt_at_max,
    }
