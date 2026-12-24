"""查干扰物库：给定 m/z，看它是不是某个已知污染物。

设计要点
========
1. **不做「最接近的一个」返回**。同一个 m/z 常常对应多个化合物
   （391.2843 = DEHP / DOP / DIOP / DNOP 四种同分异构体，低分辨质谱
   分不开）。只返回一个等于骗人。所以返回列表，全部陈列。

2. **ppm 和 Da 双容差**。低 m/z 用 Da 更直观（0.001 Da @ m/z 150 = 6.7 ppm），
   高 m/z 用 ppm 更合理（0.001 Da @ m/z 1500 = 0.67 ppm）。
   默认按 ppm 判断，但给一个 Da 下限，防止低 m/z 处要求过严。

3. **等差系列识别**。聚合物污染（PEG/PPG/硅氧烷）从来不单个出现，
   是一串间隔固定质量差的峰。查到其中一个，能反推「这可能是 PEG 系列」，
   比单条 m/z 的解释有用得多。间隔值来自库里的 repeating_units 表。

数据来源：data/contaminants.json.gz（由 build_contaminants.py 生成）
"""

from __future__ import annotations

import gzip
import json
import os
import sys

_DB: dict | None = None
_ROWS: list[dict] | None = None
_MZ_SORTED: list[float] | None = None


def _data_dir() -> str:
    """data/ 目录。和 compound_name.py 用同一套规则（打包/源码/环境变量）。

    ⚠️ 这里直接复制那套逻辑而不是 import，是为了让本模块能独立测试
       （不依赖 compound_name 的加载副作用）。
    """
    env = os.environ.get("MOLPREDICT_DATA")
    if env and os.path.isdir(env):
        return env
    if getattr(sys, "frozen", False):
        exe_dir = os.path.dirname(os.path.abspath(sys.executable))
        beside = os.path.join(exe_dir, "data")
        if os.path.isdir(beside):
            return beside
        return os.path.join(getattr(sys, "_MEIPASS", exe_dir), "data")
    return os.path.join(os.path.dirname(os.path.abspath(__file__)), "data")


_PATH_GZ = os.path.join(_data_dir(), "contaminants.json.gz")
_PATH_JSON = os.path.join(_data_dir(), "contaminants.json")

# ── 匹配容差 ──────────────────────────────────────────────────────────
# 默认 10 ppm：高分辨质谱（Orbitrap/QTOF）的实际质量精度通常在 3~5 ppm，
# 给 10 ppm 是留余量。低分辨仪器（单四极杆）误差大得多，界面上可以调。
DEFAULT_TOL_PPM = 10.0
DEFAULT_TOL_DA_MIN = 0.002   # 低 m/z 处 ppm 太小，给一个 Da 下限


def load() -> dict:
    """读库，带缓存。读不到返回空结构（不抛异常，让调用方能降级）。"""
    global _DB, _ROWS, _MZ_SORTED
    if _DB is not None:
        return _DB

    raw = None
    try:
        if os.path.exists(_PATH_GZ):
            with gzip.open(_PATH_GZ, "rt", encoding="utf-8") as f:
                raw = json.load(f)
        elif os.path.exists(_PATH_JSON):
            with open(_PATH_JSON, encoding="utf-8") as f:
                raw = json.load(f)
    except Exception:
        raw = None

    if not raw:
        _DB = {"contaminants": [], "repeating_units": [], "adducts": [],
               "solvents": [], "_count": 0}
        _ROWS = []
        _MZ_SORTED = []
        return _DB

    _DB = raw
    _ROWS = raw.get("contaminants") or []
    _MZ_SORTED = sorted(r["mz"] for r in _ROWS)
    return _DB


def available() -> bool:
    """库是否可用（文件存在且能读）。"""
    d = load()
    return bool(d.get("contaminants"))


def info() -> dict:
    """库的来源与规模，界面上标注用。"""
    d = load()
    return {
        "count": len(d.get("contaminants") or []),
        "source": d.get("_source", ""),
        "license": d.get("_license", ""),
        "built": d.get("_built", ""),
        "kinds": d.get("_kinds", {}),
        "categories": d.get("_categories", {}),
    }


def _tol_for(mz: float, tol_ppm: float, tol_da: float | None = None) -> float:
    """这个 m/z 处实际用多大容差（Da）。"""
    ppm_part = mz * tol_ppm / 1e6
    if tol_da is not None:
        return max(tol_da, ppm_part)
    return max(DEFAULT_TOL_DA_MIN, ppm_part)


def match_mz(mz: float, tol_ppm: float = DEFAULT_TOL_PPM,
             mode: str | None = None, include: tuple = ("small", "polymer"),
             limit: int = 40) -> list[dict]:
    """库里和这个 m/z 对得上的条目，按质量偏差绝对值升序。

    Args:
        mz:        目标 m/z
        tol_ppm:   容差（ppm）
        mode:      "POS" / "NEG" / None（不过滤）
        include:   包含哪些 kind。默认只查小分子和聚合物系列，
                   **不含肽段** —— 272 条角蛋白/胰蛋白酶肽段混进来，
                   查任何 m/z 都可能冒出几条，把真正的答案埋掉。
        limit:     最多返回多少条

    Returns:
        [{..., "ppm": 偏差, "rank": 排序}, ...]
    """
    load()
    if not _ROWS:
        return []

    tol = _tol_for(mz, tol_ppm)
    out = []
    for r in _ROWS:
        if mode and r.get("mode") and r["mode"] != mode:
            continue
        if include and r.get("kind") not in include:
            continue
        d = r["mz"] - mz
        if abs(d) <= tol:
            hit = dict(r)
            hit["delta_da"] = round(d, 5)
            hit["ppm"] = round(d / mz * 1e6, 2) if mz else 0.0
            out.append(hit)

    out.sort(key=lambda x: abs(x["delta_da"]))
    return out[:limit]


def match_text(keyword: str, limit: int = 200) -> list[dict]:
    """按名称/来源/分子式/别名搜索。大小写不敏感。"""
    load()
    kw = (keyword or "").strip().lower()
    if not kw or not _ROWS:
        return []
    out = []
    for r in _ROWS:
        hay = " ".join([
            str(r.get("name", "")), str(r.get("origin", "")),
            str(r.get("formula", "")), str(r.get("ion", "")),
            str(r.get("category", "")), " ".join(r.get("alts") or []),
        ]).lower()
        if kw in hay:
            out.append(dict(r))
    out.sort(key=lambda x: x["mz"])
    return out[:limit]


def match_category(category: str, limit: int = 500) -> list[dict]:
    """按类别列出全部条目。category 为空表示不限。"""
    load()
    if not _ROWS:
        return []
    out = [dict(r) for r in _ROWS
           if not category or r.get("category") == category]
    out.sort(key=lambda x: x["mz"])
    return out[:limit]


def categories() -> list[tuple[str, int]]:
    """全部类别及条数，按条数降序。界面上做筛选下拉框用。"""
    load()
    d = (_DB or {}).get("_categories") or {}
    return sorted(d.items(), key=lambda kv: -kv[1])


CATEGORY_LABEL = {
    "plasticizer": "增塑剂",
    "polymer": "聚合物/表面活性剂",
    "solvent": "溶剂",
    "buffer": "缓冲盐/离子对试剂",
    "salt": "盐/金属离子",
    "slip_agent": "滑爽剂（酰胺类）",
    "antioxidant": "抗氧剂",
    "matrix": "MALDI 基质",
    "metal_complex": "金属络合物",
    "surfactant": "表面活性剂",
    "peptide": "肽段/蛋白污染",
    "other": "其他",
}


def category_label(cat: str) -> str:
    return CATEGORY_LABEL.get(cat, cat or "未分类")


def find_series(mzs: list[float], tol_da: float = 0.02,
                min_members: int = 4, max_delta: float = 400.0) -> list[dict]:
    """在一串 m/z 里找等差系列（PEG 44、PPG 58、硅氧烷 74……）。

    🚨 为什么输入是「一串 m/z」而不是「一个 m/z」
    -------------------------------------------
    第一版拿库里的 m/z 去找系列，走不通（实测发现）：

        PEG 在库里按 H / Na / K 三种加合物循环排列，
        相邻条目差值是 21.982（Na-H）和 15.974（K-Na）交替，
        根本不是 44.0262。

    因为库是「一个 m/z 一条记录」，同一聚合物不同加合物分散排列。
    而真实样品里，PEG 污染表现为**同一加合物**的一系列峰，间隔 44。

    所以系列识别必须基于**用户数据里实际出现了哪些峰**，
    库只提供「间隔值 → 是什么聚合物」的对照。

    Args:
        mzs:        候选峰列表（从用户 EIC 里抽出来的、有信号的 m/z）
        tol_da:     判定两个峰是否构成一节等差关系的容差
        min_members: 至少几节才算一个系列（3 节才排除巧合）
        max_delta:  间隔上限，超过这个值不认为是重复单元

    Returns:
        [{"delta": 44.02621, "origin": "PEG...", "members": [...],
          "spans": [(起, 止), ...]}, ...]  按成员数降序
    """
    load()
    if not mzs or not _DB:
        return []

    units = _DB.get("repeating_units") or []
    # 同一 delta 可能有多条不同文献，合并；只保留质量差类（>1 Da）
    unit_map: dict[float, str] = {}
    for u in units:
        d = round(float(u["delta"]), 5)
        if 1.0 < d <= max_delta and d not in unit_map:
            unit_map[d] = u.get("origin", "")

    if not unit_map:
        return []

    pts = sorted(float(m) for m in mzs)
    found = []

    for d, origin in unit_map.items():
        # 对每个起点，沿 d 往后走，收集最长的连续链
        used = [False] * len(pts)
        chains = []
        for i, start in enumerate(pts):
            if used[i]:
                continue
            chain = [start]
            cur = start
            while True:
                target = cur + d
                # 在 pts 里找最接近 target 的、还没用过的点
                best_j, best_err = -1, tol_da
                for j in range(len(pts)):
                    err = abs(pts[j] - target)
                    if err <= best_err:
                        best_j, best_err = j, err
                if best_j < 0:
                    break
                chain.append(pts[best_j])
                used[best_j] = True
                cur = pts[best_j]
            if len(chain) >= min_members:
                chains.append(chain)

        for chain in chains:
            found.append({
                "delta": d,
                "origin": origin,
                "members": chain,
                "n": len(chain),
                "span": (chain[0], chain[-1]),
            })

    # 同一个系列可能被不同 delta 重复识别（比如 44 和 88 都能串起来），
    # 只保留成员最多的那个 delta
    found.sort(key=lambda x: -x["n"])

    # 🚨 过滤掉「撞出来的假系列」（2026-12-24 实测）
    # --------------------------------------------
    # 用真实数据测的时候，14.0157（CH2）在 95~142 这种低质量区
    # 串出了一堆 4 节的「系列」。那不是污染，是巧合 —— 低质量区峰
    # 本来就密集，14 Da 间隔太容易撞上。
    #
    # 真正的聚合物污染系列有三个特征，必须同时满足：
    #   ① 跨越足够宽的质量范围：PEG 系列通常从几百到上千，至少跨 10 个单元
    #   ② 相邻间距一致性好：真正的等差系列间距误差很小
    #   ③ 间隔够大：44/58/74 这种，不是 14 这种常见同系物差
    real = []
    for f in found:
        n = f["n"]
        # ① 单元数 × 间隔 = 系列总跨度
        total_span = f["span"][1] - f["span"][0]
        if total_span < 80.0:      # 太短，可能只是同系物
            continue
        # ② 检查间距一致性
        mem = f["members"]
        gaps = [b - a for a, b in zip(mem, mem[1:])]
        if not gaps:
            continue
        mean_gap = sum(gaps) / len(gaps)
        max_dev = max(abs(g - mean_gap) for g in gaps)
        if max_dev > max(0.05, mean_gap * 0.002):
            continue
        # ③ 间隔至少 20 Da：14/15/18 这类在密集区极易撞出假系列
        if f["delta"] < 20.0:
            continue
        real.append(f)

    keep = []
    for f in real:
        overlap = False
        for k in keep:
            if len(set(f["members"]) & set(k["members"])) >= min_members:
                overlap = True
                break
        if not overlap:
            keep.append(f)
    return keep[:6]
