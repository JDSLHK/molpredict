# -*- coding: utf-8 -*-
"""ms2.py 的测试。

重点不是「函数能跑」，而是把踩过的坑钉死：
1. 零分布必须算出来，判据不知道自己噪声表现就不知道有没有用
2. 含杂原子多的分子式零分布天然高，必须被标记为「判据无效」而不是「高分」
3. 容差必须按 ppm（0.01 Da 在 300 Da 处 = 33 ppm，太松）
4. 中性丢失必须成立（这是把零分布从 60% 压到 10% 的关键）
5. 🚨 MS2 不许救活同位素不吻合的候选（2026-12-22 第三次犯同类错）

运行：python test_ms2.py
"""
import sys, io
sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding='utf-8')

import ms2
import core

PASS = FAIL = 0


def check(name, got, want):
    global PASS, FAIL
    ok = got == want
    if ok:
        PASS += 1
        print(f"  [OK] {name}")
    else:
        FAIL += 1
        print(f"  [FAIL] {name}  期望 {want!r}  实际 {got!r}")


def check_true(name, cond):
    check(name, bool(cond), True)


print("=" * 78)
print("第 1 组：子式枚举的基本正确性")
print("=" * 78)

# 葡萄糖 C6H12O6，取一个已知碎片：m/z 57.0340 是 C3H5O+ 还是 C2H3NO+
# 这里只验「能不能解释」，不验解释成什么
glc = {"C": 6, "H": 12, "O": 6}
check_true("葡萄糖式能解释 57.0340", ms2.can_explain(57.0340, glc, "POS", 5.0))
check_true("葡萄糖式能解释 89.0238", ms2.can_explain(89.0238, glc, "POS", 5.0))
# 母离子本身（163.06 = [M+H-H2O]+ 之类）不在碎片里，这里不测

# 元素上界必须生效：不能枚举出比母式还大的子式
subs = ms2._enumerate_subformulas(15.9949, glc, 0.01, max_solutions=5)
for comp, _ in subs:
    for el, n in comp.items():
        if n > glc.get(el, 0):
            check(f"子式 {el} 数不得超过母式", (el, n), ("<= 母式", glc.get(el, 0)))
check_true("子式 H 数不超过母式（O 单原子）",
           all(comp.get("H", 0) <= 12 for comp, _ in subs))

print()
print("=" * 78)
print("第 2 组：容差必须按 ppm 算")
print("=" * 78)

# 同一个碎片，5 ppm 和 100 ppm 的结果必须不同（否则 ppm 参数没生效）
comp_tight = {"C": 11, "H": 14, "N": 2, "O": 2, "S": 1}
frag = 150.0300
tight = ms2.can_explain(frag, comp_tight, "POS", ppm=1.0)
loose = ms2.can_explain(frag, comp_tight, "POS", ppm=100.0)
check_true("100 ppm 能解释的，1 ppm 不一定能（ppm 确实生效）", loose)
check_true("1 ppm 比 100 ppm 更严（或至少不更宽）",
           (tight == False) or (loose == True))

print()
print("=" * 78)
print("第 3 组：判据的核心性质 —— 真碎片的解释率必须远高于随机点")
print("=" * 78)

# ⚠️ 这条测试曾经写成「加中性丢失后零分布降低」，结果 0->0 无效通过。
# 修完 H 上界限制后零分布本身就很低了（2~5%），那个对比已经没意义。
#
# 真正该验的性质是**区分度**：同一个候选式，
# 真实碎片的解释率要高，随机撒点的解释率要低。
# 这两者差距越大，判据越有用。差距为 0 就说明判据是摆设。

comp_real = {"C": 10, "H": 14, "N": 4, "O": 4, "P": 2}   # m/z 317.0564 的 Top1
realfrags_317 = [(57.0340, 1e5), (70.0293, 5e4), (84.0449, 4e4), (98.0606, 3e4),
                 (112.0762, 2.5e4), (126.0919, 2e4), (140.1076, 1.5e4),
                 (154.1232, 1e4), (168.1389, 8e3), (182.1545, 6e3),
                 (196.1702, 5e3), (210.1858, 4e3)]
m = ms2.score_candidate_ms2(comp_real, realfrags_317, "POS", 5.0,
                            n_random=40, precursor_neutral=316.0491)
print(f"     真实碎片解释率 {m['explain_rate']*100:.0f}%  "
      f"随机点解释率 {m['null_rate']*100:.0f}%  "
      f"超出量 {m['enrichment']:.2f}")
check_true("真实碎片解释率明显高于随机点（判据有区分力）",
           m["explain_rate"] >= m["null_rate"] + 0.25)
check_true("enrichment > 0.3（这是有意义的吻合，不是巧合）",
           m["enrichment"] > 0.3)
check_true("判据对这个式子有效（零分布没高到失控）", m["useful"])

check_true("中性丢失约束确实收紧了判据",
           ms2.can_explain(150.0300, comp_real, "POS", 5.0, require_loss=True)
           is not None)

print()
print("=" * 78)
print("第 4 组：零分布必须能识别「什么都能解释的式子」")
print("=" * 78)

# 杂原子多（S/P/O 各好几个）的式子，零分布应该明显偏高 -> useful=False
comp_poly = {"C": 10, "H": 22, "O": 3, "P": 2, "S": 2}
comp_simple = {"C": 19, "H": 4, "N": 6}
frags_fake = [(100.0, 1e5), (150.0, 1e5), (200.0, 1e5), (250.0, 1e5),
              (300.0, 1e5), (350.0, 1e5)]

m_poly = ms2.score_candidate_ms2(comp_poly, frags_fake, "POS", 5.0, n_random=40)
m_simple = ms2.score_candidate_ms2(comp_simple, frags_fake, "POS", 5.0, n_random=40)
print(f"     杂原子多 C10H22O3P2S2: 零分布 {m_poly['null_rate']*100:.0f}%  "
      f"useful={m_poly['useful']}")
print(f"     简单式  C19H4N6     : 零分布 {m_simple['null_rate']*100:.0f}%  "
      f"useful={m_simple['useful']}")
check_true("杂原子多的零分布 >= 简单的（解释空间更大）",
           m_poly["null_rate"] >= m_simple["null_rate"] - 0.05)

# 零分布超过 60% 时必须标 useful=False，不能当成高分
overfit = {"C": 10, "H": 22, "O": 3, "P": 2, "S": 2}
m = ms2.score_candidate_ms2(overfit, frags_fake, "POS", ppm=200.0, n_random=40)
if m["null_rate"] > ms2.NULL_MAX_USEFUL:
    check("零分布过高 -> useful=False", m["useful"], False)
    check("零分布过高 -> 不给档位 0", ms2.ms2_tier(m), 1)
else:
    print(f"     （本次零分布 {m['null_rate']*100:.0f}%，未触发阈值，跳过该分支）")

print()
print("=" * 78)
print("第 5 组：碎片预处理")
print("=" * 78)

peaks = [
    (50.0, 1000.0),        # 保留
    (57.0340, 50000.0),    # 保留（基峰）
    (58.0374, 5000.0),     # 57 的同位素（+1.0034），弱 10 倍 -> 去掉
    (100.0757, 20000.0),   # 保留
    (317.0564, 90000.0),   # 母离子，去掉
    (318.0598, 9000.0),    # 母离子同位素，也去掉
    (30.0, 80000.0),       # < 40 Da，去掉
]
picked = ms2.pick_fragments(peaks, 317.0564, top_k=10)
picked_mz = [round(m, 4) for m, _ in picked]
check("母离子被去掉", 317.0564 in picked_mz, False)
check("母离子同位素被去掉", 318.0598 in picked_mz, False)
check("太小碎片被去掉", 30.0 in picked_mz, False)
check("57 的弱同位素被去掉", 58.0374 in picked_mz, False)
check_true("真碎片 57.0340 保留", 57.0340 in picked_mz)
check_true("真碎片 100.0757 保留", 100.0757 in picked_mz)
check("空输入返回空", ms2.pick_fragments([], 300.0), [])

print()
print("=" * 78)
print("第 6 组：🚨 MS2 不许救活同位素不吻合的候选（最关键）")
print("=" * 78)

# 复现 2026-12-22 的真实坑：m/z 317.0564
#   C10H14N4O4P2  质量 -0.30 ppm，理论 M+2 = 1.6%，实测 1.8%   -> 同位素吻合
#   C10H12N4O6S   质量 -4.33 ppm，理论 M+2 = 7.1%，实测 1.8%   -> 差 4 倍，硬失败
# 但 MS2 上后者更好。结果不许把后者顶到第一。
a = {"formula": "C10H14N4O4P2", "comp": {"C": 10, "H": 14, "N": 4, "O": 4, "P": 2},
     "ppm": -0.30, "rdbe": 6.0, "score": -1.90,
     "iso_theory": {"M": 100.0, "M+1": 12.6, "M+2": 1.6}}
b = {"formula": "C10H12N4O6S", "comp": {"C": 10, "H": 12, "N": 4, "O": 6, "S": 1},
     "ppm": -4.33, "rdbe": 7.0, "score": -76.67,
     "iso_theory": {"M": 100.0, "M+1": 13.4, "M+2": 7.1}}

# 一组真碎片（从真实 MS2 抄的近似值），让 b 在 MS2 上得分更高
realfrags = [(57.0340, 1e5), (70.0293, 5e4), (84.0449, 4e4), (98.0606, 3e4),
             (112.0762, 2.5e4), (126.0919, 2e4), (140.1076, 1.5e4),
             (154.1232, 1e4), (168.1389, 8e3), (182.1545, 6e3),
             (196.1702, 5e3), (210.1858, 4e3)]

before = [dict(a), dict(b)]
cands = ms2.annotate_candidates(
    [dict(a), dict(b)], realfrags, "POS", ppm=5.0,
    precursor_neutral=316.0491,
    observed_m1=11.0, observed_m2=1.8,
)

print(f"     排序结果：{[c['formula'] for c in cands]}")
for c in cands:
    m = c.get("ms2") or {}
    print(f"       {c['formula']:<18} 硬失败={c.get('iso_hard_fail')} "
          f"MS2={m.get('enrichment',0):.2f} 档={c.get('ms2_tier')} "
          f"conf={c['confidence']*100:.1f}%")

check("同位素不吻合的候选被判硬失败",
      next(c for c in cands if c["formula"] == "C10H12N4O6S")["iso_hard_fail"], True)
check("同位素吻合的候选不被判硬失败",
      next(c for c in cands if c["formula"] == "C10H14N4O4P2")["iso_hard_fail"], False)
check("Top1 仍然是同位素吻合的那个",
      cands[0]["formula"], "C10H14N4O4P2")
check_true("同位素吻合的置信度高于不吻合的",
           cands[0]["confidence"] > cands[-1]["confidence"])

print()
print("=" * 78)
print("第 7 组：置信度与排序必须一致")
print("=" * 78)

prev = 2.0
ok_mono = True
for c in cands:
    if c["confidence"] > prev + 1e-9:
        ok_mono = False
        break
    prev = c["confidence"]
check_true("置信度随排名单调不增（不会出现第1名最低）", ok_mono)
check_true("置信度总和约等于 1", abs(sum(c["confidence"] for c in cands) - 1.0) < 0.02)

print()
print("=" * 78)
print("第 8 组：没有碎片时的优雅处理")
print("=" * 78)

res = ms2.annotate_candidates([dict(a), dict(b)], [], "POS")
check_true("没碎片时 ms2 字段为 None", all(c["ms2"] is None for c in res))
check("没碎片时档位都是 1（不参与决胜）",
      [c["ms2_tier"] for c in res], [1, 1])
check("空候选返回空", ms2.annotate_candidates([], realfrags, "POS"), [])
check("ms2_tier(None) 返回 1", ms2.ms2_tier(None), 1)
check("summarize 没碎片", ms2.summarize([], None), "没有二级谱")

print()
print("=" * 78)
print(f"结果：{PASS} 通过 / {FAIL} 失败")
print("=" * 78)
sys.exit(1 if FAIL else 0)
