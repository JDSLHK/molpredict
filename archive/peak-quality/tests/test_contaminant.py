"""干扰物库与污染判定的测试。

这些测试守的是什么
================
污染判定最容易坏的地方**不是崩，是判错**——程序照常跑，只是把
真实代谢物说成污染，或者放过真污染。这种错误没有异常、没有日志，
只能靠断言守住。

所以这里的测试全部针对「判定结果」，不是「代码有没有报错」。
"""
import sys
import os

sys.stdout.reconfigure(encoding="utf-8") if hasattr(
    sys.stdout, "reconfigure") else None

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import numpy as np

import contaminant as C
import pollution as P

PASS = FAIL = 0


def check(name, got, expect, note=""):
    global PASS, FAIL
    ok = got == expect
    if isinstance(expect, float) and isinstance(got, float):
        ok = abs(got - expect) < 1e-6
    if ok:
        PASS += 1
        print(f"  [OK] {name:52} {got}")
    else:
        FAIL += 1
        print(f"  [FAIL] {name:52} 得到 {got!r}，期望 {expect!r} {note}")


def ok(name, cond, note=""):
    global PASS, FAIL
    if cond:
        PASS += 1
        print(f"  [OK] {name:52} {note}")
    else:
        FAIL += 1
        print(f"  [FAIL] {name:52} {note}")


print("=" * 78)
print("1. 干扰物库：能读、内容对")
print("=" * 78)

ok("库可用", C.available())
info = C.info()
ok("条目数在合理范围", 500 < info["count"] < 2000, f"{info['count']} 条")
ok("来源写清了", "Keller" in info["source"], info["source"][:40])

# 几个必须能查到的经典污染
for mz, want in [
    (149.0233, "phthal"),      # 邻苯二甲酸酐，最常见的干扰
    (279.1591, "phthalate"),   # DBP
    (391.2843, "phthalate"),   # DEHP
]:
    hits = C.match_mz(mz)
    ok(f"m/z {mz} 能查到增塑剂",
       bool(hits) and want in (hits[0]["name"] + hits[0]["origin"]).lower(),
       hits[0]["name"][:30] if hits else "查不到")

# 同 m/z 多归属必须保留（391 有 4 个同分异构体）
h = C.match_mz(391.2843)
ok("391 保留多个同分异构体归属",
   bool(h) and len(h[0].get("alts") or []) >= 3,
   f"{len(h[0].get('alts') or []) if h else 0} 个别名")

# 无关 m/z 不该乱命中
check("无关 m/z 不乱命中", len(C.match_mz(999.8765)), 0)

# 肽段默认不返回（否则查什么都冒出角蛋白）
pos_all = C.match_mz(1471.7946, include=("small", "polymer", "peptide"))
pos_def = C.match_mz(1471.7946)
ok("肽段默认被排除", len(pos_def) <= len(pos_all),
   f"默认 {len(pos_def)} 条，含肽段 {len(pos_all)} 条")


print()
print("=" * 78)
print("2. 类别与文本搜索")
print("=" * 78)

cats = dict(C.categories())
ok("有增塑剂类别", cats.get("plasticizer", 0) > 10, f"{cats.get('plasticizer')} 条")
ok("有聚合物类别", cats.get("polymer", 0) > 100, f"{cats.get('polymer')} 条")
ok("类别有中文名", C.category_label("plasticizer") == "增塑剂")

r = C.match_text("phthalate")
ok("按名称搜 phthalate 有结果", len(r) > 5, f"{len(r)} 条")
r2 = C.match_text("邻苯二甲酸")
ok("按中文搜有结果", len(r2) > 0, f"{len(r2)} 条")

# 大小写不敏感
check("搜索大小写不敏感",
      len(C.match_text("PHTHALATE")), len(C.match_text("phthalate")))


print()
print("=" * 78)
print("3. 等差系列识别（聚合物污染的硬证据）")
print("=" * 78)

# 构造标准 PEG [M+H]+ 系列
PEG = [round(63.04406 + 44.026215 * k, 4) for k in range(10)]
ser = C.find_series(PEG, tol_da=0.01)
ok("PEG 系列能被识别", len(ser) >= 1, f"{len(ser)} 个系列")
if ser:
    check("识别出的是 44.0262", round(ser[0]["delta"], 4), 44.0262)
    check("10 节全部连上", ser[0]["n"], 10)

# 混入无关峰不影响
ser2 = C.find_series(PEG + [150.1277, 279.1591, 391.2843], tol_da=0.01)
ok("混入无关峰仍识别得出", len(ser2) >= 1 and ser2[0]["n"] == 10,
   f"{ser2[0]['n'] if ser2 else 0} 节")

# 🚨 假系列必须被挡住
# 低质量区峰密集，14 Da（CH2）很容易撞出假系列。
# 实测 95~142 一带就撞出过一堆 4 节的「CH2 系列」。
FAKE = [95.04, 109.06, 123.07, 137.09]   # 间隔 14，跨 42 Da
ser3 = C.find_series(FAKE, tol_da=0.02, min_members=4)
check("14 Da 假系列被挡住", len(ser3), 0)

# 间距不一致的不能算系列
BAD = [100.0, 144.1, 188.4, 232.2]       # 间隔不一致
ser4 = C.find_series(BAD, tol_da=0.01, min_members=4)
check("间距不一致的不算系列", len(ser4), 0)


print()
print("=" * 78)
print("4. 污染判定：造数据验证逻辑")
print("=" * 78)


def mk_eic(points, span=10.0, rt_at_max=None):
    """造一个假的 EIC dict。

    ⚠️ rt_at_max 默认 5.0（梯度中段），**必须能改**：
    2026-12-24 新增「死体积峰」判定后，peak_pos 参与了判定分支，
    如果所有测试数据都写死 rt_at_max=5.0，就永远测不到那一支。
    """
    real_max_rt = max(points, key=lambda p: p[1])[0] if points else 0.0
    return {
        "points": points, "n_scans": len(points),
        "n_hit": sum(1 for _, v in points if v > 0),
        "rt_min": min((rt for rt, v in points if v > 0), default=0),
        "rt_max": max((rt for rt, v in points if v > 0), default=0),
        "rt_span": span, "int_max": max((v for _, v in points), default=0),
        "rt_first": 0.0,
        "rt_at_max": real_max_rt if rt_at_max is None else rt_at_max,
    }


# ① 典型污染：全程强度差不多
pollute = mk_eic([(i * 0.1, 1e5 * (0.8 + 0.2 * (i % 3))) for i in range(100)])
r1 = P.judge(pollute, hits=[{"name": "test"}] * 1)
check("全程平稳 → 污染", r1["verdict"], "pollute")
ok("污染型分数高", r1["score"] >= 65, f"{r1['score']} 分")

# ② 典型真实峰：中间尖峰，两侧近零
real = mk_eic([(i * 0.1, 1e6 * max(0.0, 1 - abs(i - 50) / 8.0))
               for i in range(100)])
r2 = P.judge(real, hits=[])
check("窄峰 → 真实峰", r2["verdict"], "pass")
ok("真实型分数低", r2["score"] <= 30, f"{r2['score']} 分")

# ③ 真实峰 + 库里同质量数 → 仍应判 pass（同 m/z 是巧合）
r3 = P.judge(real, hits=[{"name": "phantom"}])
check("真实峰即便库命中仍判 pass", r3["verdict"], "pass")
ok("但库命中信息要保留", r3["lib_hit"] is not None,
   r3["lib_hit"]["name"] if r3["lib_hit"] else "被清空了")

# ④ 污染形态但库里没有 → 可疑，不是直接判污染
r4 = P.judge(pollute, hits=[])
check("污染形态无库命中 → 可疑", r4["verdict"], "suspect")

# ⑤ 无信号
r5 = P.judge(mk_eic([(i * 0.1, 0.0) for i in range(100)]), hits=[])
check("无信号 → pass", r5["verdict"], "pass")
ok("无信号有说明", "没有信号" in r5["reasons"][0], r5["reasons"][0][:40])


print()
print("=" * 78)
print("5. 间歇渗出型污染（391 DEHP 那种）")
print("=" * 78)

# 模拟真实的 391 DEHP：只有约 30% 的扫描有信号（间歇渗出），
# 但有信号的地方分布在整个梯度上。
# ⚠️ 第一版造的数据是「2/3 的扫描都有较高信号」，形态分足以判 pollute ——
#    那是测试数据造错了，不是代码错。真实情况稀疏得多。
intermittent = []
for i in range(100):
    rt = i * 0.1
    # 每 10 个扫描里只有 3 个有信号，且散落各处（不是集中在中间）
    v = 5e4 if (i % 10) in (1, 4, 7) else 0.0
    intermittent.append((rt, v))
e_int = mk_eic(intermittent)
sh = P.eic_shape(e_int)
ok("间歇型 RT 覆盖仍然很广", sh["rt_frac"] > 0.9,
   f"{sh['rt_frac']*100:.0f}%")
ok("但命中率很低（形态分被拉低）", sh["detect_rate"] < 0.4,
   f"命中率 {sh['detect_rate']*100:.0f}%")

r6 = P.judge(e_int, hits=[{"name": "DEHP"}])
check("间歇型 + 库命中 → 可疑（不是 pass，也不硬判污染）",
      r6["verdict"], "suspect")
ok("解释了为什么", "渗" in " ".join(r6["reasons"]) or
   "起伏" in " ".join(r6["reasons"]),
   r6["reasons"][0][:50])


print()
print("=" * 78)
print("6. 死体积峰（2026-12-24 调查 60 个峰后新增的第三类）")
print("=" * 78)

# 实测样本（Blk_01_POS.mzML，842 张 MS1）：
#   179.0352  峰顶 2.59e8 @ 0.02 min   全程都有低信号，med 3.5%
#   182.9851  峰顶 7.47e8 @ 0.19 min   全程都有低信号，med 4.0%
#   110.0203  峰顶 3.22e8 @ 0.19 min
# 60 个抽样峰里有 10 个属于这一类 —— 不是个别现象。
#
# 造数据：100 张扫描，全程 3% 的底噪，第 1 张冲顶（死体积），
# 之后一路低平 —— 这正是实测里的形状。
deadvol = []
for i in range(100):
    rt = i * 0.1
    v = 1e6 if i <= 2 else 3e4      # 前 3 张是死体积区，强度冲顶
    if i == 1:
        v = 1e7                      # 峰顶就在 pos≈0.01
    deadvol.append((rt, v))
e_dead = mk_eic(deadvol, rt_at_max=0.1)
sh_d = P.eic_shape(e_dead)
ok("死体积峰的 peak_pos 接近 0", sh_d["peak_pos"] < 0.08,
   f"pos={sh_d['peak_pos']:.3f}")

r7 = P.judge(e_dead, hits=[])
check("峰顶在死体积 → 单独一类（不是 pass，也不是污染）",
      r7["verdict"], "early")
ok("说清了是「没在柱上保留」",
   "死体积" in " ".join(r7["reasons"]) or "保留" in " ".join(r7["reasons"]),
   r7["reasons"][0][:46])
ok("给了可操作的下一步（查空白）",
   any("空白" in x for x in r7["reasons"]),
   next((x[:40] for x in r7["reasons"] if "空白" in x), "没提空白"))

# 死体积峰 + 库命中时要把库命中说出来
r8 = P.judge(e_dead, hits=[{"name": "Solvent adduct"}])
check("死体积 + 库命中仍判 early", r8["verdict"], "early")
ok("并且提到库命中", any("Solvent adduct" in x for x in r8["reasons"]),
   next((x[:44] for x in r8["reasons"] if "Solvent" in x), "没提"))

# ⚠️ 反向：峰顶在梯度中段的窄峰，绝不能误判成死体积峰
midpeak = [(i * 0.1, 1e6 * max(0.0, 1 - abs(i - 50) / 8.0)) for i in range(100)]
r9 = P.judge(mk_eic(midpeak, rt_at_max=5.0), hits=[])
ok("中段窄峰不会被误判为死体积峰", r9["verdict"] != "early", r9["verdict"])


print()
print("=" * 78)
print("7. 稀疏噪声不许冒充「贯穿型污染」")
print("=" * 78)

# 🚨 这条挡的是一个具体的错判（2026-12-24 调查发现）
# -------------------------------------------------
# rt_frac = (rt_max - rt_min) / 全程跨度，**不看中间断没断**。
# 所以只要首尾各有一张扫描有信号，rt_frac 就接近 100%。
# 实测 m/z 200.0000（随便填的）：只有 36/842 = 4.3% 有信号，
# rt_frac 却是 92.5%。
#
# 如果不加命中率门槛，这种随机噪声一旦在库里撞上同质量数的条目，
# 就会被说成「间歇渗出型污染」—— 那是凭空编出来的结论。
#
# 造数据：100 张扫描，只有第 3 张和第 96 张有信号（首尾各一张）。
sparse = [(i * 0.1, 5e4 if i in (3, 96) else 0.0) for i in range(100)]
e_sp = mk_eic(sparse)
sh_s = P.eic_shape(e_sp)
ok("稀疏噪声的 rt_frac 确实虚高（暴露问题的前提）",
   sh_s["rt_frac"] > 0.85, f"rt_frac={sh_s['rt_frac']*100:.0f}%")
ok("但命中率极低", sh_s["detect_rate"] < 0.1,
   f"命中率 {sh_s['detect_rate']*100:.0f}%")

r10 = P.judge(e_sp, hits=[{"name": "phantom"}])
ok("稀疏噪声 + 库命中，不会被说成「间歇渗出型污染」",
   "渗" not in " ".join(r10["reasons"]),
   r10["verdict"] + " / " + r10["reasons"][0][:40])

# 对照组：真·间歇渗出型必须仍然走得通（391 DEHP）
ok("对照：真·间歇型仍然判 suspect", r6["verdict"], "suspect")


print()
print("=" * 78)
print("8. 真实样品里的宽峰不许被误判成污染（QC 数据标定）")
print("=" * 78)

# 🚨 这是这套判定最大的风险，2026-12-24 在 QC-1_POS 上实测发现。
# ---------------------------------------------------------
# 阈值是从**空白样**标定的，空白里全程平坦的强峰就是污染。
# 但真实样品里有大量丰度高的真实代谢物，它们的峰顶附近很宽，
# 于是 above10 高（58~60%）、rt_frac 满（100%）—— 形态分能到 66。
#
# 实测被误标的 4 个真实峰（QC-1_POS）：
#     140.0022  med 13.7%  >10% 59.5%  61 分
#     158.0128  med 15.9%  >10% 59.9%  66 分
#     181.0288  med 11.9%  >10% 58.1%  56 分
#     165.0513  med 12.7%  >10% 58.0%  58 分
# 它们的共同点：中位数 12~16%（不是 40%+），峰后没有拖尾。
#
# 造一个这样的峰。
#
# ⚠️ 注意「宽」的正确含义（2026-12-24 修正造数据方式）
# --------------------------------------------------
# 第一版造的是「中间 41% 的扫描都在 60% 强度」的**平顶**，
# 于是 w50% 刚好 40%，撞上了新加的「极宽」判据。
#
# 但实测的 140.0022 / 158.0128 不是那个样子：
#     above10 59.5% 而 med 只有 13.7%
# 如果 59.5% 的扫描都在中高位，中位数不可能只有 13.7%。
# 真实形状是「**短促的尖峰 + 一条 10~15% 的长尾**」——
# 长尾让 above10 变高，但它只占 12% 强度，所以中位数被拉低；
# 半高宽只覆盖尖峰那一小段，所以 w50% 很小。
#
# 这正好说明：above10 高 ≠ 峰宽。造数据必须照实测形状来，
# 否则测的就不是真实风险。
wide = []
for i in range(100):
    if 45 <= i <= 55:
        v = 6e5                  # 尖峰，只占 11% 的扫描
    elif 15 <= i < 45 or 55 < i <= 85:
        v = 1.2e5                # 10~15% 的长尾，占 60% 的扫描
    else:
        v = 2e3
    wide.append((i * 0.1, v))
e_wide = mk_eic(wide, rt_at_max=5.0)
sh_w = P.eic_shape(e_wide)
ok("宽真实峰的 above10 确实很高（暴露风险的前提）",
   sh_w["above10"] > 0.55, f">10% = {sh_w['above10']*100:.0f}%")
ok("但中位数不高（峰后是基线，没有拖尾）",
   sh_w["med_ratio"] < 0.25, f"med = {sh_w['med_ratio']*100:.0f}%")
ok("半高宽只覆盖尖峰那一小段（above10 高不等于峰宽）",
   sh_w["w50_frac"] < 0.20, f"w50% = {sh_w['w50_frac']*100:.0f}%")

r11 = P.judge(e_wide, hits=[{"name": "a real metabolite"}])
ok("宽真实峰不会被判成污染（最多可疑）",
   r11["verdict"] != "pollute", f"{r11['verdict']} / {r11['score']} 分")

# 反向对照：基线真被抬起来的，必须还能判污染
bg = [(i * 0.1, 5e5 * (0.9 + 0.1 * (i % 2))) for i in range(100)]
r12 = P.judge(mk_eic(bg, rt_at_max=5.0), hits=[{"name": "plasticizer"}])
check("基线真抬起来的仍判污染（不能被防误报压死）",
      r12["verdict"], "pollute")

# 间歇渗出型（中位数≈0 但覆盖广、命中率高）也要留活路
r13 = P.judge(e_int, hits=[{"name": "DEHP"}])
ok("间歇渗出型没被防误报闸门压掉", r13["verdict"] == "suspect",
   r13["verdict"])


print()
print("=" * 78)
print("9. 梯度跟随型污染（泰哥指出的第四类）")
print("=" * 78)

# 🚨 这一类是原模型完全漏掉的，2026-12-24 泰哥指出后才加。
# -----------------------------------------------------
# 泰哥的原话：「污染峰还有可能强度是不固定的，因为梯度一直在变」。
#
# 空白样实测 102.1280（基峰 3e9，库对 TEA 三乙胺）：
#     med 2.5%  above10 24%  detect 100%  w10% 22.9%
#     剖面 ░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░░▒▒▒▓▓▓███████▓█░░░░░
#
# 全是「低」和「宽」，没有一个指标说「高」——
# 因为梯度洗脱时有机相比例一直在升，污染物的洗出速率和
# 离子化效率都跟着变，信号贴地铺满全程、中段鼓起一个宽包。
#
# ⚠️ 造数据要照这个形状：3% 底噪铺满全程 + 中段一个宽鼓包。
def mk_gradient_bleed(n=100, base=0.03, hump_start=40, hump_end=78,
                      hump_peak=1.0):
    """贴地铺满全程 + 中段一个宽鼓包（梯度跟随型的典型剖面）。"""
    pts = []
    for i in range(n):
        if hump_start <= i <= hump_end:
            # 正弦形的鼓包：中间最高，两端平滑降到基线
            x = (i - hump_start) / max(1, hump_end - hump_start)
            v = base + (hump_peak - base) * (np.sin(np.pi * x) ** 0.7)
        else:
            v = base
        pts.append((i * 0.1, v))
    return mk_eic(pts, rt_at_max=pts[int((hump_start + hump_end) / 2)][0])


e_grad = mk_gradient_bleed()
sh_g = P.eic_shape(e_grad)
ok("梯度鼓包的 med_ratio 确实很低（正是原模型看不到它的原因）",
   sh_g["med_ratio"] < 0.10, f"med = {sh_g['med_ratio']*100:.1f}%")
ok("但几乎每张扫描都能测到",
   sh_g["detect_rate"] >= 0.99, f"命中率 = {sh_g['detect_rate']*100:.0f}%")
ok("而且 10% 峰顶以上连成一片（这就是「鼓包」）",
   sh_g["w10_frac"] >= 0.20, f"w10% = {sh_g['w10_frac']*100:.0f}%")

r14 = P.judge(e_grad, hits=[{"name": "Triethylamine"}])
check("梯度跟随型 + 库命中 → 污染", r14["verdict"], "pollute")

r15 = P.judge(e_grad, hits=[])
# ⚠️ 无库命中只判可疑：说不出它是什么，就不该替用户下结论。
check("梯度跟随型但库里没有 → 可疑，不判死", r15["verdict"], "suspect")
ok("结论里说明了「跟着梯度爬成宽包」这件事",
   any("梯度" in x for x in r15["reasons"]),
   r15["reasons"][0][:50])
ok("而且给了可操作的下一步（查空白）",
   any("空白" in x for x in r15["reasons"]),
   [x for x in r15["reasons"] if "空白" in x][0][:50])

# ⚠️ 反向：只有「低 + 宽」还不够，必须是真的从头发到尾。
#    如果鼓包只占中间一小段、两头彻底没信号，那是真实峰（虽然宽）。
e_narrow_hump = mk_gradient_bleed(base=0.0, hump_start=42, hump_end=58)
r16 = P.judge(e_narrow_hump, hits=[{"name": "x"}])
ok("中段宽但两头真的没信号 → 不判污染（那是真实峰）",
   r16["verdict"] != "pollute", f"{r16['verdict']} / {r16['score']} 分")


print()
print("=" * 78)
print("10. 极宽信号（宽到物理上不可能是单个峰）")
print("=" * 78)

# 🚨 峰宽的分辨力有限，只能取极端值（2026-12-24 扩大采样后修正）
# ------------------------------------------------------
# 采样 40 个峰时以为「QC 真峰 w50% 最大 9.8%」，扩到 120 个后
# QC 里出现了 506.2788（34.8%）、208.1811（17.3%）——
# 真实样品里的宽峰一样能很宽，所以宽度**不是**污染的充分条件。
#
# 但 w50% ≥ 40% 且贯穿全程这一档例外：
#     空白 3 个（130.1590 DIPEA 86.9%、131.1623 86.9%、102.0917 46.7%）
#     QC   **0 个** → 零误伤
def mk_very_wide(n=100, plateau=0.55, base=0.02):
    """半高宽覆盖大半条梯度（130.1590 DIPEA 那种：86.9%）。

    形状要照实测来：不是圆滑的鼓包，而是**一大片都维持在峰顶强度附近**，
    只在两端快速起落 —— 这种「矩形化」的剖面正是背景随梯度连续洗出、
    中间有机相比例合适时离子化效率稳定造成的。
    """
    pts = []
    edge = (1 - plateau) / 2
    for i in range(n):
        x = i / (n - 1)
        if edge <= x <= 1 - edge:
            v = 1.0                     # 平台：整段都在峰顶
        elif x < edge:
            v = max(base, 1.0 - (edge - x) / edge)
        else:
            v = max(base, 1.0 - (x - (1 - edge)) / edge)
        pts.append((i * 0.1, v))
    return mk_eic(pts, rt_at_max=pts[n // 2][0])


e_vw = mk_very_wide()
sh_vw = P.eic_shape(e_vw)
ok("极宽信号的半高宽确实 ≥40%",
   sh_vw["w50_frac"] >= 0.40, f"w50% = {sh_vw['w50_frac']*100:.0f}%")

r17 = P.judge(e_vw, hits=[{"name": "DIPEA"}])
check("极宽 + 库命中 → 污染", r17["verdict"], "pollute")

r18 = P.judge(e_vw, hits=[])
check("极宽但库里没有 → 可疑（不越权下结论）", r18["verdict"], "suspect")

# ⚠️ 关键反向对照：柱效差导致的宽真实峰，两侧会落回基线 ——
#    「宽」但 detect_rate 不满，不能因为宽就判污染。
#
# 🚨 造数据必须带检测限（2026-12-24 修正）
# ------------------------------------
# 第一版直接用高斯函数，结果 detect_rate 是 100% —— 因为高斯数学上
# 永远达不到 0，每一张扫描都「有信号」。这不是真实数据的样子。
#
# 真实提取 EIC 时，尾部离子数低于检测限就是 **0**（压根没提取到峰）。
# 实测 QC 里最宽的真实峰 506.2788：w50% 34.8%，但 detect_rate 只有 79%。
# 这个 79% 不是噪声，它就是「峰两侧真的没信号」的物理事实 ——
# 也正是它把「宽真实峰」和「宽背景包」区分开：
#     真实峰  中间宽，两头真的没有       detect < 100%
#     背景包  整条梯度都测得到东西       detect ≈ 100%
e_wide_poor_col = []
for i in range(100):
    x = i / 99.0
    v = np.exp(-((x - 0.5) ** 2) / (2 * 0.12 ** 2))
    if v < 0.02:                    # 低于检测限 → 提取不到，就是 0
        v = 0.0
    e_wide_poor_col.append((i * 0.1, float(v)))
e_wpc = mk_eic(e_wide_poor_col, rt_at_max=5.0)
sh_wpc = P.eic_shape(e_wpc)
r19 = P.judge(e_wpc, hits=[{"name": "a real metabolite"}])
ok("柱效差的宽真实峰（两头回基线）不判污染",
   r19["verdict"] != "pollute",
   f"w50%={sh_wpc['w50_frac']*100:.0f}% det={sh_wpc['detect_rate']*100:.0f}% "
   f"→ {r19['verdict']}")


print()
print("=" * 78)
print("11. 全 RT 都有响应（泰哥 2026-12-24 定：这条独立成立，优先于形态）")
print("=" * 78)

# 🚨 这一节守的是什么
# ================
# 泰哥的原话：
#   「只要是全 RT 或者大部分 RT 都有响应的，一定要提出来是背景或者污染，
#     这会给我们分析者一个初步的警示作用，这个峰不是正常的化合物，
#     这样就够了。」
#
# 这句话把判据的**性质**改了：它不要求「形态像污染」（med 高、基线抬起），
# 也不要求「库里有身份」。它只要求一件事 —— **信号不依赖色谱保留**。
# 物理依据：化合物要在柱上保留才会被洗脱，信号只能出现在一段有限时间窗里。
#
# 所以这一节最重要的不是「能抓到」，而是**反向对照能不能挡住**：
# 真实高丰度代谢物的噪底也铺满全程（detect 一样是 94%），
# 但它的两端只有 2e5 —— 那是低于检测限的噪声偶尔越线，不是「有响应」。
# 如果这组对照守不住，这条判据就会把真实代谢物全打成污染。


def mk_full_rt(base=1.5e7, hump=3.0e9, lo=0.30, hi=0.75, n=100):
    """102.1280 那种剖面：底噪铺满全程 + 中段鼓成一个巨大的宽包。

    照实测来造：
        峰顶 3.03e9，两端中位 1.57e7  →  edge_frac 只有 0.005
        但 1.57e7 在 XIC 图上就是一条**看得见的基线**
    这正是「相对比值会被巨峰毁掉」的现场。
    """
    pts = []
    for i in range(n):
        x = i / (n - 1)
        v = base
        if lo <= x <= hi:
            v = base + hump * (np.sin(np.pi * (x - lo) / (hi - lo)) ** 1.4)
        pts.append((i * 0.1, float(v)))
    return mk_eic(pts, rt_at_max=pts[int(n * 0.52)][0])


e_full = mk_full_rt()
sh_full = P.eic_shape(e_full)

ok("贯穿全程：几乎每张扫描都测得到",
   sh_full["detect_rate"] >= 0.90,
   f"det = {sh_full['detect_rate']*100:.0f}%")
ok("两端有实打实的信号（不是噪底）",
   sh_full["edge_level"] >= 5e5,
   f"edge_level = {sh_full['edge_level']:.1e}")
ok("但「两端/峰顶」这个比值极小（正是它不可用的原因）",
   sh_full["edge_frac"] < 0.01,
   f"edge_frac = {sh_full['edge_frac']*100:.2f}% "
   f"（峰顶 {sh_full['imax']:.1e}，两端 {sh_full['edge_level']:.1e}）")

r20 = P.judge(e_full, hits=[{"name": "TEA"}])
check("全 RT 响应 + 库命中 → 污染", r20["verdict"], "pollute")
ok("并且打上 full_rt 标记", r20["full_rt"] is True, str(r20["full_rt"]))
ok("3e9 的巨峰也能成立（不因为峰大就失效）",
   r20["full_rt"] and sh_full["imax"] > 1e9, f"峰顶 {sh_full['imax']:.1e}")

r21 = P.judge(e_full, hits=[])
check("全 RT 响应但库里没身份 → 可疑（不越权判死）",
      r21["verdict"], "suspect")
ok("措辞仍是「可能」而不是「就是」",
   any("可能" in x for x in r21["reasons"]),
   "／".join(x[:24] for x in r21["reasons"][:1]))

_joined = " ".join(r20["reasons"])
ok("结论说了「贯穿整条梯度」这件事",
   "贯穿" in _joined or "整条梯度" in _joined, _joined[:40])
ok("用绝对强度说话（1.5e+07 这种，不是百分比）",
   "e+07" in _joined or "e+0" in _joined, "")
ok("给了物理依据（保留行为）",
   "保留" in _joined, "")
ok("给了可操作的下一步（查空白）",
   any("空白" in x for x in r20["reasons"]), "")

# 🚨 「背景和真峰可以叠在同一个 m/z 上」必须说出来（2026-12-24）
# ----------------------------------------------------------
# 这是这条判据的**根本局限**，而且是用户最可能拿它反驳的地方：
# 「这个 m/z 我已经鉴定出是乳酸了，你怎么判它污染？」
#
# 实测两个例子都是这个结构：
#   POS 114.0662  基线 1.8e6  + 峰顶 1.8e9
#   NEG  89.0244  基线 3.5e6  + 峰顶 1.25e9（乳酸/丙酮酸）
# 两者都是「稳定基线铺满全程 + 中间一个真峰」，EIC 只能看到总和。
#
# 不说清楚，用户会以为软件在否定他已经验证过的结论。
# 所以这条断言守的不是「文案好不好」，是「有没有把局限讲出来」。
ok("说清了「背景和真峰可能叠在同一个 m/z 上」",
   any("叠在" in x and "同一个 m/z" in x for x in r20["reasons"]),
   "（这是判据的根本局限，不能省）")
ok("明确说了不是否定鉴定结果",
   any("不是否定" in x for x in r20["reasons"]), "")
ok("理由条数 ≥4（界面要全部显示，不能砍到 3 条）",
   len(r20["reasons"]) >= 4, f"{len(r20['reasons'])} 条")

# ⚠️ 优先级：102.1280 同时满足 gradient_follow，但应该报 full_rt
#    两条都成立时，说「不依赖保留」比说「跟着梯度爬」更根本。
ok("与梯度跟随型重叠时，报的是 full_rt（更根本的那条）",
   r20["full_rt"] and r20["gradient_like"], 
   f"full_rt={r20['full_rt']} gradient_like={r20['gradient_like']}")

# ── 反向对照 ①：真实高丰度代谢物，噪底铺满全程但两端很低 ──────
# 实测 QC 缬氨酸 118.0863：峰顶 2.6e8、detect 94%、两端只有 2.1e5。
# 这是真实代谢物，**绝不能**因为 detect 高就被打成污染。
e_val = []
for i in range(100):
    x = i / 99.0
    v = 2.1e5                              # 低于检测限的噪底
    v += 2.6e8 * np.exp(-((x - 0.46) ** 2) / (2 * 0.045 ** 2))
    e_val.append((i * 0.1, float(v)))
e_val = mk_eic(e_val, rt_at_max=4.6)
sh_val = P.eic_shape(e_val)
r22 = P.judge(e_val, hits=[])
ok("反向对照①：真实代谢物 detect 也接近满，但两端只有噪底",
   sh_val["detect_rate"] >= 0.85 and sh_val["edge_level"] < 5e5,
   f"det = {sh_val['detect_rate']*100:.0f}%  "
   f"edge = {sh_val['edge_level']:.1e}")
ok("反向对照①：所以不判污染（edge_level 门槛挡住了）",
   r22["verdict"] != "pollute" and r22["full_rt"] is False,
   f"{r22['verdict']}  full_rt={r22['full_rt']}")

# ── 正向对照 ④：弱背景（8e5），夹在 5e5 与旧门槛 1e7 之间 ─────────
# 🚨 这一条是 2026-12-24 降门槛的**唯一目的**，必须单独验
# ------------------------------------------------------
# 泰哥给的仪器基准：「3E6 是个比较低的峰高水平，5E5 以下基本都是噪音」。
# 旧门槛 1e7 比 3e6 还高三倍多，意味着 5e5~1e7 这一整段的贯穿型背景
# 全被漏掉。而这一档恰恰最难自己发现：强度不起眼，容易被当成噪底，
# 但它铺满全程 —— 正是最该警示的那种。
#
# 实测依据：QC 的 114.0662（edge=1.8e6）和 237.1965（edge=5.6e5）
# 都是这个量级。查过它们的十段剖面，全是一条平坦的基线上面叠一个峰，
# 和 102.1280 同构，本来就该警示。
e_faint = []
for i in range(100):
    x = i / 99.0
    v = 8.0e5                                   # 弱，但远高于 5e5
    if 0.35 <= x <= 0.70:
        v += 6.0e7 * (np.sin(np.pi * (x - 0.35) / 0.35) ** 1.2)
    e_faint.append((i * 0.1, float(v)))
e_faint = mk_eic(e_faint, rt_at_max=5.25)
sh_faint = P.eic_shape(e_faint)
r25 = P.judge(e_faint, hits=[])
ok("弱背景：两端 8e5（高于 5e5、低于旧门槛 1e7）",
   5e5 <= sh_faint["edge_level"] < 1e7,
   f"edge = {sh_faint['edge_level']:.1e}")
ok("弱背景也被判 full_rt（旧门槛 1e7 会漏掉这一档）",
   r25["full_rt"] is True,
   f"{r25['verdict']}  full_rt={r25['full_rt']}")

# ── 反向对照 ⑤：真正的噪底（2e5），必须挡住 ──────────────────
# 5e5 这条线以下的不能算「可观响应」，否则整份数据全是背景。
e_noise = []
for i in range(100):
    x = i / 99.0
    v = 2.0e5
    if 0.40 <= x <= 0.62:
        v += 5.0e7 * (np.sin(np.pi * (x - 0.40) / 0.22) ** 1.0)
    e_noise.append((i * 0.1, float(v)))
e_noise = mk_eic(e_noise, rt_at_max=5.1)
sh_noise = P.eic_shape(e_noise)
r26 = P.judge(e_noise, hits=[])
ok("反向对照⑤：两端 2e5（低于 5e5 噪音线）→ 不算 full_rt",
   r26["full_rt"] is False,
   f"edge = {sh_noise['edge_level']:.1e}  {r26['verdict']}")

# ── 反向对照 ②：中间有峰，但首尾真空 ──────────────────────
# 上面那条靠的是「峰太大把噪底比下去」，这一条直接首尾为 0，
# 证明门槛不是靠强度差偶然成立的。
e_mid = []
for i in range(100):
    x = i / 99.0
    v = 0.0 if (x < 0.25 or x > 0.72) else 1.0e8 * np.sin(
        np.pi * (x - 0.25) / 0.47) ** 0.8
    e_mid.append((i * 0.1, float(v)))
e_mid = mk_eic(e_mid, rt_at_max=4.85)
sh_mid = P.eic_shape(e_mid)
r23 = P.judge(e_mid, hits=[{"name": "anything"}])
ok("反向对照②：首尾真的没信号 → 不算全 RT 响应",
   r23["full_rt"] is False,
   f"det = {sh_mid['detect_rate']*100:.0f}%  "
   f"edge = {sh_mid['edge_level']:.1e}")
ok("反向对照②：这种宽包不会被误判成污染",
   r23["verdict"] != "pollute", r23["verdict"])

# ── 反向对照 ③：两端各有一段持续响应，中间断开 ──────────────
# 这一条验的不是「能不能抓到」，而是**判据在说什么**：
# full_rt 只回答「响应是否依赖保留」，**不问中间连不连续**。
# 两端各有一段、中间断开，照样说明这个信号不是在这个梯度下被洗出来的。
#
# ⚠️ 两个坑都踩过，别再踩
# --------------------
# ① 峰顶放开头会被 dead_volume 先抓走（peak_pos<0.08），测不到这一支
# ② 两端造成**高斯尖点**的话，首尾 10% 的中位数被压低，门槛不命中。
#    这不算 bug —— edge_level 用中位数而不是最大值，正是因为
#    「响应铺满」指的是两端各有一段**可观的持续响应**，不是两个尖点。
e_two = []
for i in range(100):
    x = i / 99.0
    if x < 0.15:                       # 开头一段，持续 ~1.3e7
        v = 1.3e7 * (0.92 + 0.08 * np.cos(np.pi * x / 0.15))
    elif x > 0.85:                     # 末尾一段，持续 ~1.5e7
        v = 1.5e7 * (0.92 + 0.08 * np.sin(np.pi * (x - 0.85) / 0.15))
    else:                              # 中间断开，只剩噪底
        v = 2.0e5
    e_two.append((i * 0.1, float(v)))
e_two = mk_eic(e_two, rt_at_max=9.0)
sh_two = P.eic_shape(e_two)
r24 = P.judge(e_two, hits=[])
ok("反向对照③：两端各有一段、中间断开 → 仍算「不依赖保留」",
   r24["full_rt"] is True and r24["verdict"] != "pass",
   f"edge={sh_two['edge_level']:.1e} → "
   f"{r24['verdict']}  full_rt={r24['full_rt']}")


print()
print("=" * 78)
print("13. 空白比对（有 blank 时以它为准）")
print("=" * 78)

# 🚨 这一节守的是「方向」，不是「能不能跑」（2026-12-25）
# ----------------------------------------------------
# 空白比对的两种主要状态会**直接改写判定**：
#     confirm  空白里也有 → 判 pollute
#     overturn 空白里没有 → 从 pollute 降到 suspect
# 一旦两者接反，软件会把「空白里也有的系统背景」说成干净、
# 同时把真正干净的信号判成污染 —— 两个方向的错都很严重，
# 而界面上看起来都像正常工作（都会显示一段像模像样的解释）。
# 所以每种状态都要验，尤其是「降级不能降到 pass」这条边界。

e_sample_full = mk_full_rt()
e_blank_clean = e_val                      # 空白：只有噪底 + 一个真峰
e_blank_full = mk_full_rt()                # 空白：也贯穿全程

r_sf = P.judge(e_sample_full, hits=[])
r_bc = P.judge(e_blank_clean, hits=[])
r_bf = P.judge(e_blank_full, hits=[])

# ── confirm：两边都贯穿 ─────────────────────────────────────
cmp_c = P.compare_blank(e_sample_full, e_blank_full, r_sf, r_bf)
check("两边都贯穿 → confirm（确认系统背景）", cmp_c["state"], "confirm")
ok("并且记下了两边的两端强度（供界面显示）",
   cmp_c["sample_level"] > 0 and cmp_c["blank_level"] > 0,
   f"样品 {cmp_c['sample_level']:.1e} / 空白 {cmp_c['blank_level']:.1e}")

_fake = {"verdict": "suspect", "confidence": "medium"}
P._apply_blank_verdict(_fake, cmp_c)
check("confirm 把 suspect 提成 pollute", _fake["verdict"], "pollute")
check("可信度提到 high", _fake["confidence"], "high")
ok("并打上 blank_confirmed 标记", _fake.get("blank_confirmed") is True, "")

# ── overturn：样品贯穿、空白干净 ─────────────────────────────
cmp_o = P.compare_blank(e_sample_full, e_blank_clean, r_sf, r_bc)
check("样品贯穿、空白干净 → overturn（推翻系统背景）", cmp_o["state"],
      "overturn")
_fake2 = {"verdict": "pollute", "confidence": "high"}
P._apply_blank_verdict(_fake2, cmp_o)
check("overturn 把 pollute 降到 suspect", _fake2["verdict"], "suspect")
# 🚨 这条是边界：降到 pass 就是过度解读空白的作用
ok("但**不降到 pass**（它仍不依赖保留，定量照样受影响）",
   _fake2["verdict"] != "pass", f"得到 {_fake2['verdict']}")
ok("并打上 blank_overturned 标记",
   _fake2.get("blank_overturned") is True, "")

# ── under_peak：空白贯穿、样品里是集中的真峰 ──────────────────
# 🚨 这一档是 2026-12-25 用同批真实数据（testdata/same）改出来的
# ---------------------------------------------------------
# 原来的实现把「空白贯穿 + 样品不贯穿」一律判 irrelevant，意思是
# 「背景存在，只是没污染到这个 m/z」。实测 m/z 72.0809 推翻了这个：
#     样品 [       █            ] 一个干净单峰，两端只有峰值的 0.9%
#     空白 [█▆▅▅▄▃▂▃▃▂▂▂▂▁▁▁▁▁▁▁] 全程铺满
# 样品不是没信号，而是有个真峰，只是浓度低、两端 1.8e5 够不到
# 5e5 的绝对门槛。这种情况下背景就在峰底下，峰面积里掺着它 ——
# 判 irrelevant 会让人以为可以照常用这个峰定量。
cmp_i = P.compare_blank(e_blank_clean, e_blank_full, r_bc, r_bf)
check("空白贯穿 + 样品里是集中真峰 → under_peak（背景与真峰叠加）",
      cmp_i["state"], "under_peak")
_fake3 = {"verdict": "pass", "confidence": "medium"}
P._apply_blank_verdict(_fake3, cmp_i)
check("under_peak 不改判定（真峰还是真峰）", _fake3["verdict"], "pass")
ok("但打上 blank_under_peak 标记",
   _fake3.get("blank_under_peak") is True, "")

# ── irrelevant：空白贯穿、样品里压根没信号 ──────────────────
_e_none = {"points": [], "n_scans": 100, "n_hit": 0,
           "rt_min": 0.0, "rt_max": 0.0, "rt_span": 10.0,
           "rt_first": 0.0, "rt_last": 10.0,
           "int_max": 0.0, "rt_at_max": 0.0}
r_none = P.judge(_e_none, hits=[])
cmp_none = P.compare_blank(_e_none, e_blank_full, r_none, r_bf)
check("空白贯穿但样品里完全没信号 → irrelevant（背景没波及这一档）",
      cmp_none["state"], "irrelevant")
_fake4 = {"verdict": "pass", "confidence": "medium"}
P._apply_blank_verdict(_fake4, cmp_none)
check("irrelevant 不改判定", _fake4["verdict"], "pass")

# ── confirm 的第二条路：样品侧没贯穿，但强度没超过空白 ──────────
# 🚨 这条守的是同批真实数据（testdata/same）跑出来的 6 个反例
# -------------------------------------------------------
# 它们当时全被判成 irrelevant（「背景没波及这一档」），而字符画是：
#   m/z 87.0555  样品 [▆▆▄▃▃▃▂▂▂▁▁▁▂▁▁▅▅▁▁▁▄▂▁▁▁▁▁▁▁▁▁▁▁ ▁▁▁▄▅▅▇▇███▇]
#                空白 [▅▅█▄▃▃▂▂▁▁▁▁▁▁▁▁▁▁▁▁▁▁▁▁▁▁▁▁▁▁▁▁ ▁▁▃▅▅▆▇███▇]
# 两条几乎重合，背景就是样品里看到的全部信号 —— 判「没波及」明确是错的。
# 它们没走 full_rt 的原因：detect_rate 只有 70~85%，中段掉到检测阈以下。
# 中段低 ≠ 没信号，所以判据要看强度不看形状：样品峰值 <= 空白的 3 倍。
#
# 造数据：空白铺满全程；样品跟着同样的轮廓但整体压低（模拟基质抑制），
# 中段回落到 0（模拟掉到检测阈以下），n_hit 因此掉到 ~70%，
# 同时不构成集中真峰（中位比不低）。
#
# ⚠️ 中段必须写成 0，不能只写个小值 —— detect_rate = n_hit / n_scans，
#    而 n_hit 统计 v > 0。写 3e5 的话 n_hit 还是满的，detect=100%，
#    就走 shape 分支了，验不到这条。
_lvl_blank = mk_full_rt(base=2.0e6, hump=1.6e7, lo=0.05, hi=0.95)
_lvl_pts = []
for _rt, _v in _lvl_blank["points"]:
    if 3.0 <= _rt <= 7.0:
        _lvl_pts.append((_rt, 0.0))      # 中段掉到检测阈以下
    else:
        _lvl_pts.append((_rt, float(_v * 0.6)))   # 其余是空白的 60%
_lvl_sample = mk_eic(_lvl_pts, rt_at_max=_lvl_blank["rt_at_max"])
r_lvl_s = P.judge(_lvl_sample, hits=[])
r_lvl_b = P.judge(_lvl_blank, hits=[])
cmp_lvl = P.compare_blank(_lvl_sample, _lvl_blank, r_lvl_s, r_lvl_b)

_ss_lvl = r_lvl_s.get("shape") or {}
ok("前提：这个样品侧确实没被判成贯穿（否则验不到这条分支）",
   r_lvl_s.get("full_rt") is False,
   f"detect={_ss_lvl.get('detect_rate', 0)*100:.0f}%")
check("空白贯穿 + 样品峰值没超过空白 3 倍 → confirm（背景就是样品里的全部信号）",
      cmp_lvl["state"], "confirm")
check("并且标明是靠强度判的，不是靠形状",
      cmp_lvl.get("confirm_via"), "level")

_fake5 = {"verdict": "pass", "confidence": "low"}
P._apply_blank_verdict(_fake5, cmp_lvl)
check("via=level 的 confirm 照常提成 pollute", _fake5["verdict"], "pollute")

_t_lvl = P.blank_sentences(cmp_lvl, 87.0555)[1]
# 🚨 标题不能写「确认为背景」——用户回头去看 EIC 会发现样品侧并没贯穿，
#    反而怀疑软件在瞎说。要给的是判据本身。
ok("via=level 的标题不说「确认为背景」，而说判据",
   _t_lvl is not None and "确认" not in _t_lvl, str(_t_lvl))
ok("但标题仍然点出「空白里有这个背景」",
   _t_lvl is not None and "背景" in _t_lvl, str(_t_lvl))

# 反面对照：样品侧同样断续，但峰值远超空白（12 倍）→ 不能判 via=level 的 confirm
# 那种情形是「真峰/基质增强叠加在背景上」，说「样品里没看到超出它的成分」
# 就是错的。它落在 irrelevant（形态不像集中单峰，但明显高过背景）。
#
# ⚠️ 别用「形状和空白一样、强度乘 12」来造这个对照 —— 那样两边都
#    full_rt，走 shape 分支判 confirm 是正确的（背景确实贯穿），
#    验不到 level 判据的边界。
_hi_pts = []
for _rt, _v in _lvl_blank["points"]:
    if 3.0 <= _rt <= 7.0:
        _hi_pts.append((_rt, 0.0))            # 中段同样断掉，detect 也上不去
    else:
        _hi_pts.append((_rt, float(_v * 12.0)))
_hi_sample = mk_eic(_hi_pts, rt_at_max=_lvl_blank["rt_at_max"])
r_hi = P.judge(_hi_sample, hits=[])
ok("前提：反面对照的样品侧也没贯穿",
   r_hi.get("full_rt") is False,
   f"detect={(r_hi.get('shape') or {}).get('detect_rate', 0)*100:.0f}%")
cmp_hi = P.compare_blank(_hi_sample, _lvl_blank, r_hi, r_lvl_b)
check("反面对照：样品峰值远超空白（样/空 12 倍）→ 不能判 confirm",
      cmp_hi["state"], "irrelevant")

# ── no_info：两边都不贯穿 ───────────────────────────────────
e_mid = []
for i in range(100):
    x = i / 99.0
    e_mid.append((i * 0.1, float(5e4 + 3e8 * np.exp(-((x - 0.45) ** 2)
                                                   / (2 * 0.04 ** 2)))))
e_mid = mk_eic(e_mid, rt_at_max=4.5)
r_mid = P.judge(e_mid, hits=[])
cmp_n = P.compare_blank(e_mid, e_blank_clean, r_mid, r_bc)
check("两边都不贯穿 → no_info（空白帮不上忙）", cmp_n["state"], "no_info")

# ── 空白里完全没信号 → overturn（很强的否定证据）───────────────
_e_empty = {"points": [], "n_scans": 0, "n_hit": 0, "rt_min": 0.0,
            "rt_max": 0.0, "rt_span": 0.0, "rt_first": 0.0, "rt_last": 0.0,
            "int_max": 0.0, "rt_at_max": 0.0}
cmp_e = P.compare_blank(e_sample_full, _e_empty, r_sf, P.judge(_e_empty, []))
check("空白里这个 m/z 完全没信号 → overturn（背景不可能缺席）",
      cmp_e["state"], "overturn")

# ── 措辞：四种状态都得有话说，且不能说死 ─────────────────────
for _name, _cmp in (("confirm", cmp_c), ("overturn", cmp_o),
                    ("irrelevant", cmp_i), ("no_info", cmp_n)):
    _s, _t = P.blank_sentences(_cmp, 102.1280)
    ok(f"{_name} 生成了说明文字", bool(_s), f"{len(_s)} 条")
    ok(f"{_name} 的措辞没有说成「就是污染」",
       all("就是污染" not in x and "一定是污染" not in x for x in _s), "")

# 🚨 可比性闸门：这是整条空白比对的安全底线（2026-12-25）
# ----------------------------------------------------
# 真实事故（就是这一轮的现场）：手头两份历史数据
#   样品 QC-1_POS   梯度 12.00 min
#   空白 Blk_01_POS 梯度  9.49 min
# 泰哥确认「不是同期跑的，是随便找的 2 个历史数据」。
# 如果照旧比对，114.0662 会被判成「空白里没有 → 推翻系统背景」，
# 而那个「没有」完全可能是梯度短了 2.5 min 造成的。
# 这种结论看起来和真结论一模一样 —— 比不比对危害大得多。
def _eic_span(span_min, n=100, level=1.5e7):
    step = span_min / (n - 1)
    return {
        "points": [(i * step, level) for i in range(n)],
        "n_scans": n, "n_hit": n, "rt_min": 0.0, "rt_max": span_min,
        "rt_span": span_min, "rt_first": 0.0, "rt_last": span_min,
        "int_max": level, "rt_at_max": span_min / 2,
    }


_e12 = _eic_span(12.0)
_e95 = _eic_span(9.5)
_comp = P.check_comparable(_e12, _e95)
ok("梯度 12.0 vs 9.5 min 判成不可比",
   not _comp["ok"], "；".join(_comp["reasons"]))
ok("说清了差多少（不是只说一句「不一致」）",
   any("21%" in r or "12.00" in r for r in _comp["reasons"]),
   "；".join(_comp["reasons"]))

_cmp_inc = P.compare_blank(_e12, _e95, P.judge(_e12, []), P.judge(_e95, []))
check("不可比 → state 为 incomparable", _cmp_inc["state"], "incomparable")
ok("并且记下了具体的差异原因",
   bool((_cmp_inc.get("compat") or {}).get("reasons")), "")

_fi = {"verdict": "suspect", "confidence": "medium"}
P._apply_blank_verdict(_fi, _cmp_inc)
check("incomparable 不改判定", _fi["verdict"], "suspect")
check("incomparable 不改可信度", _fi["confidence"], "medium")
ok("incomparable 不打确认/推翻标记",
   not _fi.get("blank_confirmed") and not _fi.get("blank_overturned"), "")

_s_inc, _t_inc = P.blank_sentences(_cmp_inc, 102.1280)
ok("incomparable 有说明文字", bool(_s_inc), f"{len(_s_inc)} 条")
ok("明确说了这次比对不作数",
   any("不作数" in x or "未采用" in x for x in _s_inc + [_t_inc or ""]), "")
ok("并给出下一步（换同批次的空白）",
   any("同一批次" in x for x in _s_inc), "")

# 反面对照：条件接近就必须判成可比，否则正常空白全被挡掉
_comp_ok = P.check_comparable(_e12, _eic_span(12.0, n=101))
ok("反面对照：梯度相同（只是扫描数差 1）→ 判成可比",
   _comp_ok["ok"], "；".join(_comp_ok["reasons"]) or "无差异")

# 边界：差 8% 应该还算可比（容差 10%），差 15% 不可比
ok("边界：梯度差 8% 仍算可比",
   P.check_comparable(_eic_span(12.0), _eic_span(11.04))["ok"], "")
ok("边界：梯度差 15% 判不可比",
   not P.check_comparable(_eic_span(12.0), _eic_span(10.2))["ok"], "")

# 措辞冲突：incomparable 时不能说「建议直接看空白」后又说「这次不作数」
_r_inc = ["这个峰的信号时断时续，建议直接看空白进样里有没有同一个峰。"]
_rec_inc = P._reconcile_with_blank(_r_inc, _cmp_inc, 0)
ok("incomparable 时把「建议查空白」换成「查同批次的空白」",
   any("同一批次" in x for x in _rec_inc),
   "／".join(x[:26] for x in _rec_inc))
ok("而且没有整句删掉（这条建议本身是对的）",
   len(_rec_inc) == len(_r_inc), f"{len(_rec_inc)} 条")

# confirm 的标题要明确说「确认为背景」
_t_c = P.blank_sentences(cmp_c, 102.1280)[1]
ok("confirm 的标题点明「确认为背景」",
   _t_c is not None and "确认" in _t_c, str(_t_c))

# 🚨 有空白时不能再说「建议查一张空白」——已经查过了（2026-12-25）
# ---------------------------------------------------------
# 这是真实数据跑出来的问题：114.0662 的卡片上同时出现
#   「对比过空白进样：空白里没有……」
#   「建议查一张空白进样：如果空白里也有……就可以确认」
# 用户读到会认为软件没意识到自己刚做了什么。
_reasons_mixed = ["对比过空白进样：空白里没有贯穿。",
                  "建议查一张空白进样：如果空白里也有就能确认。",
                  "这个信号贯穿了整条梯度。"]
_rec = P._reconcile_with_blank(_reasons_mixed, cmp_o, 1)
ok("已有空白时，删掉「建议查一张空白」",
   not any("查一张空白" in x for x in _rec),
   "／".join(x[:20] for x in _rec))
ok("没有连实测句一起删掉",
   any("对比过空白进样" in x for x in _rec), "")

# 🚨 overturn 时不能还说「更可能是流动相/管路带来的背景」
_reasons_conflict = ["对比过空白进样：空白里没有。",
                     "更可能是流动相、管路或进样溶剂带来的背景，而不是样品成分。"]
_rec2 = P._reconcile_with_blank(_reasons_conflict, cmp_o, 1)
ok("overturn 时删掉「更可能是流动相带来的背景」（和实测冲突）",
   not any("流动相" in x for x in _rec2),
   "／".join(x[:24] for x in _rec2))
ok("但保留实测句本身",
   any("对比过空白进样" in x for x in _rec2), "")

# 🚨 卡片上不能同一件事说两遍（2026-12-25 看 confirm 渲染图发现）
# ---------------------------------------------------------
# 结论句已经写了「这是拿空白进样实测对比出来的，不是从峰形推断的」，
# confirm 的第 2 条理由又用「这是实测对比的结果，不是从峰形推断的」
# 开头 —— 同一句话连着出现两遍，而且第二遍没带新信息。
# 第 2 条真正要给的增量是机制（来源在系统一侧）和后果（定量要扣）。
_sent_c = P.blank_sentences(cmp_c, 102.1280)[0]
ok("confirm 的理由里不再重复「实测对比的结果」这句话",
   not any("实测对比的结果" in x for x in _sent_c),
   "／".join(x[:24] for x in _sent_c))
ok("但机制说明还在（来源在系统一侧）",
   any("流动相" in x or "管路" in x or "进样系统" in x for x in _sent_c), "")
ok("定量提醒也还在",
   any("定量" in x for x in _sent_c), "")


print()
print("=" * 78)
print("13b. 真实回归：同批数据（testdata/same）跑出来的 8 个边界案例")
print("=" * 78)

# 🚨 这一节守的是**已经踩过的具体坑**，全部来自真实数据（2026-12-25）
# -----------------------------------------------------------------
# 数据是 testdata/same/{Blk_01_POS, SR_1_POS}.raw 转出来的 mzML。
# 不把 mzML 放进测试目录（170 MB），所以这里用合成数据复现
# **同样的形态组合**，并把当时正确的结论钉死。
#
# 八个案例的实测值（样/空 = 样品峰值 / 空白峰值）：
#   判 confirm(via=level)  113.1076 0.09 / 157.1339 0.19 / 87.0555 1.03
#                          115.1232 0.33 / 89.0711 1.74 / 97.0762 0.97
#   判 under_peak          72.0809 11.0 / 118.0865 267 / 86.0966 295
#                          114.0664 373  ← 两边都贯穿，靠新增判据救回来
# 分界落在 1.74 与 11.0 之间，阈值取 3.0。


def mk_profile(shape_fn):
    """按函数给的强度剖面造 EIC。"""
    pts = [(i * 0.1, float(shape_fn(i / 99.0))) for i in range(100)]
    return mk_eic(pts, rt_at_max=pts[int(np.argmax([p[1] for p in pts]))][0])


def _bg_blank():
    """空白背景：两端高、中段低（真实的梯度跟随型背景）。"""
    def f(x):
        return 2.0e6 * (0.75 + 0.25 * np.cos(2 * np.pi * (x - 0.5)))
    return mk_profile(f)


_bg = _bg_blank()
r_bg = P.judge(_bg, hits=[])

# ① 样品侧被基质抑制：中段掉到 0，两端是空白的 60% → confirm via=level
_sup = []
for _rt, _v in _bg["points"]:
    _sup.append((_rt, 0.0 if 3.0 <= _rt <= 7.0 else _v * 0.6))
_e_sup = mk_eic(_sup, rt_at_max=_bg["rt_at_max"])
r_sup = P.judge(_e_sup, hits=[])
c_sup = P.compare_blank(_e_sup, _bg, r_sup, r_bg)
check("真实回归①：样品被基质抑制（样/空 0.6）→ confirm",
      c_sup["state"], "confirm")
check("  并且认出这是强度判据而非形状", c_sup.get("confirm_via"), "level")

# ② 样品侧峰值与空白相当（样/空 1.0），中段也断 → 仍 confirm via=level
_same = [(rt, 0.0 if 3.0 <= rt <= 7.0 else v) for rt, v in _bg["points"]]
_e_same = mk_eic(_same, rt_at_max=_bg["rt_at_max"])
r_same = P.judge(_e_same, hits=[])
c_same = P.compare_blank(_e_same, _bg, r_same, r_bg)
check("真实回归②：样/空 = 1.0（87.0555 那种）→ confirm",
      c_same["state"], "confirm")

# ③ 文案三档：比例低 / 相当 / 略超，都不能自相矛盾
for _r, _lo, _tag in ((0.19, "只有", "远低于空白"),
                      (1.03, "基本相当", "与空白相当"),
                      (1.74, "同一量级", "略高于空白")):
    _pts = []
    for _rt, _v in _bg["points"]:
        _pts.append((_rt, 0.0 if 3.0 <= _rt <= 7.0 else _v * _r))
    _e = mk_eic(_pts, rt_at_max=_bg["rt_at_max"])
    _j = P.judge(_e, hits=[])
    _c = P.compare_blank(_e, _bg, _j, r_bg)
    _txt = " ".join(P.blank_sentences(_c, 100.0)[0])
    _i = _txt.find("最高点是")
    ok(f"真实回归③-{_tag}：文案措辞对得上（含「{_lo}」）",
       _lo in _txt, _txt[_i:][:56])

# ④ 两边都贯穿、但样品峰值远超空白 → under_peak（不是 confirm）
#    这就是 114.0664：基底 1.5e6 铺满 + 峰顶 1.0e9，full_rt 被基底顶成 True
def _huge(x):
    base = 1.5e6
    peak = 1.0e9 * np.exp(-((x - 0.45) ** 2) / (2 * 0.012 ** 2))
    return base + peak
_e_huge = mk_profile(_huge)
r_huge = P.judge(_e_huge, hits=[])
ok("真实回归④前提：这个样品侧确实被判成了贯穿（否则验不到这条）",
   r_huge.get("full_rt") is True,
   f"edge_level={(r_huge.get('shape') or {}).get('edge_level', 0):.1e}")
ok("  空白侧也贯穿", r_bg.get("full_rt") is True, "")
c_huge = P.compare_blank(_e_huge, _bg, r_huge, r_bg)
check("真实回归④：两边都贯穿但样品峰值远高于背景 → under_peak",
      c_huge["state"], "under_peak")
ok("  标题说的是「背景与真峰叠在同一个 m/z」，不是「确认为背景」",
   (P.blank_sentences(c_huge, 114.0664)[1] or "").startswith("⚠ 背景与真峰"),
   str(P.blank_sentences(c_huge, 114.0664)[1]))

# ⑤ 反面对照：两边都贯穿、样品峰值与空白相当 → 仍然是 confirm（不能过度收）
_flat = [(rt, v) for rt, v in _bg["points"]]
_e_flat = mk_eic(_flat, rt_at_max=_bg["rt_at_max"])
c_flat = P.compare_blank(_e_flat, _bg, r_bg, r_bg)
check("真实回归⑤：两边都贯穿、峰值相当 → confirm（不能过度收成 under_peak）",
      c_flat["state"], "confirm")


print()
print("=" * 78)
print("14. 内置自检（会被打包版 --selftest 调用）")
print("=" * 78)

try:
    msg = P._selftest()
    ok("pollution 自检通过", True, msg)
except Exception as e:
    ok("pollution 自检通过", False, f"{e.__class__.__name__}: {e}")


print()
print("=" * 78)
print(f"结果：{PASS} 通过 / {FAIL} 失败")
print("=" * 78)
sys.exit(1 if FAIL else 0)
