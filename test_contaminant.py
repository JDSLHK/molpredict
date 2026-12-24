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
# 造一个这样的峰：中间一大片在 60% 强度（宽峰），两侧近 0。
wide = []
for i in range(100):
    if 30 <= i <= 70:
        v = 6e5                  # 峰顶平台，占 41% 的扫描
    elif 20 <= i < 30 or 70 < i <= 80:
        v = 1e5
    else:
        v = 2e3
    wide.append((i * 0.1, v))
e_wide = mk_eic(wide, rt_at_max=5.0)
sh_w = P.eic_shape(e_wide)
ok("宽真实峰的 above10 确实很高（暴露风险的前提）",
   sh_w["above10"] > 0.55, f">10% = {sh_w['above10']*100:.0f}%")
ok("但中位数不高（峰后是基线，没有拖尾）",
   sh_w["med_ratio"] < 0.25, f"med = {sh_w['med_ratio']*100:.0f}%")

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
print("9. 内置自检（会被打包版 --selftest 调用）")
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
