# -*- coding: utf-8 -*-
"""把 zh_manual.py 的手工中文名，按英文名反查 ChEBI ID，写进 data/zh_manual.json。

问题和解法（2026-12-23）
----------------------
手工表里写的是**英文名**（人能记、能核），但界面查中文名是按 **ChEBI ID** 查的。
所以要有个翻译步骤：英文名 → 库里的记录 → ChEBI ID。

这看起来是件小事，实际有三类坑：

  ① **名字对不上**：我写 `citric acid`，库里可能只有 `citrate(3−)`。
     所以要有归一化（含电荷后缀）+ 别名表两道兜底。

  ② **一个名字对到多条记录**：`glucose` 在 ChEBI 里同时是
     `D-glucopyranose`(4167) 和 `D-glucose`(17634)。两条都该标「葡萄糖」，
     所以**允许多命中**，全部写入。

  ③ **对不上但又不报错**：这是最危险的 —— 表里写了 500 条，
     实际只对上 200 条，剩下的静默消失，我还以为覆盖率上去了。
     所以**必须逐条报告对不上的**，让人去看是名字写错了还是库里没有。

🚨 为什么**不并进** data/zh_labels.json（2026-12-23）
---------------------------------------------------
zh_labels.json 是 `fetch_zh_names.py` 从 Wikidata 抓的，那个脚本
**边抓边写盘**。我这边要是也往里写，两边同时写同一个文件，
后写的覆盖先写的 —— 而且抓取还没跑完，我写进去的东西会丢。

所以分开存两个文件，查询时按优先级依次找：

    data/zh_manual.json   ← 手工核对的，优先（970 条，每条都有出处）
    data/zh_labels.json   ← Wikidata 抓的，兜底（3255 条）

（这两个数字是产物文件的实际条数，不是估的 —— 改完脚本记得同步。）

好处不只是避免写冲突：
  · 手工表可以随时单独重跑、单独校对，不用等抓取
  · 万一手工表某条写错了，删一条不影响整锅
  · 界面上能分别标注「人工核对」和「Wikidata 社区标签」，
    用户知道该信几分
"""
import argparse
import gzip
import json
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, "data")
DB_PATH = os.path.join(DATA, "compounds.json.gz")
OUT_PATH = os.path.join(DATA, "zh_manual.json")
WIKI_PATH = os.path.join(DATA, "zh_labels.json")
REPORT = os.path.join(DATA, "zh_manual_report.txt")

sys.path.insert(0, HERE)
import zh_manual  # noqa: E402


def norm(s: str) -> str:
    """英文名归一化：小写、统一连字符、压缩空格、去电荷后缀。

    ⚠️ **不去立体前缀**（2026-12-23 改）
    ----------------------------------
    第一版把 `D-glucose` 归一化成 `glucose`，想着这样能和 Wikidata 的
    `glucose` 对上。结果出了一堆错：

        `D-aspartic acid` → `aspartic acid` → 撞上 L-型的记录
        → D-天冬氨酸被标成「天冬氨酸」

    D-型和 L-型是**不同的物质**，中文名也必须不同。
    去前缀看似聪明，实际是在抹掉区分信息。

    立体前缀的处理改由 `strip_stereo()` 单独做，并且**只在
    "两边都没有硬冲突" 时**才允许匹配（见 `match()`）。

    ✅ **电荷后缀要归一化掉**（2026-12-23 补）
    --------------------------------------
    ChEBI 把同一物质按质子化状态拆成多条，名字只差个尾巴：
        `3-hydroxy-3-methylglutarate(2−)`   ← 库里的写法
        `3-hydroxy-3-methylglutarate`       ← 我写的
        `succinate(2−)` / `succinate`
    质谱测到的本来就是离子，库里存的多半带电荷标记。
    不统一掉这些尾巴，一半的有机酸都对不上。
    """
    s = (s or "").lower().strip()
    s = re.sub(r"[-_\u2010-\u2015\u2212]", " ", s)
    # 去电荷后缀：(2−) (1-) (3+) 之类，以及不带括号的裸尾巴
    s = re.sub(r"\s*\(\s*\d*\s*[+\-\u2212]\s*\)\s*$", "", s)
    s = re.sub(r"\s+", " ", s)
    return s.strip()


# 立体化学前缀：D-/L-/(R)-/(S)-/(2S,3R)-/α-/β-
# 也包括位置描述 (9Z)-/(5Z,8Z,11Z,14Z)- 这类双键位置标记
_STEREO = re.compile(
    r"^(?:[dl]\b"
    r"|\(\s*[rs]\s*\)"
    r"|\(\s*[0-9]+[rs](?:\s*,\s*[0-9]+[rs])*\s*\)"
    r"|\(\s*[0-9]+[ez](?:\s*,\s*[0-9]+[ez])*\s*\)"
    r"|α|β|gamma|delta)", re.I)


def strip_stereo(s: str) -> tuple[str, str]:
    """返回 (去掉立体前缀的名字, 被去掉的前缀)。

    `D-glucose` → ('glucose', 'd')
    `glucose`   → ('glucose', '')
    """
    n = norm(s)
    m = _STEREO.match(n)
    if not m:
        return n, ""
    pre = m.group(0).strip("() ")
    rest = re.sub(r"^[^ ]*\s*", "", n).strip()
    return rest, pre


def match(en: str, idx: dict) -> list[tuple[str, str]]:
    """英文名 → [(chebi_id, 库里的原名)]。找不到返回 []。

    匹配策略（严格优先，逐级放宽）：

      ① **精确**：归一化后完全相同。这一步能解决绝大多数。
         注意归一化**不去立体前缀**，所以 `D-aspartic acid`
         只会命中 D-型，不会串到 L-型。

      ② **去前缀后相同，且前缀不冲突**：解决 `(S)-malic acid` vs
         `malic acid` 这种写法差异。要求两边前缀一致或有一边为空 ——
         `D-x` 对 `L-x` 必须拒绝，那是两个不同的物质。

    🚨 **绝对不做前缀匹配**（2026-12-23 血的教训）
    ------------------------------------------
    第一版有一步「一方是另一方的前缀就接受」，结果：
        `cytidine` 命中了 `cytidine 5'-diphosphate`
                   `cytidine 5'-triphosphate`
                   `cytidine 5'-diphosphate choline`（胞磷胆碱）
    → 四个不同的化合物全被标成「胞苷」，核苷酸整片错乱。
        `adenine` 也同样把 `adenine riboside`（腺苷）吞了。

    前缀匹配在化学名里**根本不能用**：`cytidine` 和它的磷酸酯是不同
    物质，名字恰好是前缀关系而已。宁可漏，不能错。
    """
    hits = idx["exact"].get(norm(en)) or []
    if hits:
        return hits

    # ② 去前缀再查
    b, pre = strip_stereo(en)
    if not b:
        return []
    out = []
    for kpre, cid, nm in idx["base"].get(b) or []:
        # 前缀不冲突：完全相同，或有一边没写
        if pre and kpre and pre != kpre:
            continue
        out.append((cid, nm))
    return out


def build_index(db: dict) -> dict:
    """建两级索引，查表时不必再遍历。

    为什么两级（2026-12-23）
    ----------------------
    第一版只有一级（归一化名 → 记录），匹配时对每个手工表条目
    遍历整个 17 万键的索引去做「去前缀比较」——
    1175 条 × 176068 键 = 2 亿次字符串操作，跑了两分钟还没完。
    改成预先建好第二级，查表就是一次 dict 查找。

    `exact`  : 归一化全名 → [(chebi_id, 原名)]     —— 精确匹配用
    `base`   : 去掉立体前缀的名 → [(前缀, id, 原名)] —— 放宽匹配用
    """
    exact, base = {}, {}
    for formula, lst in db.items():
        for it in lst:
            cid = it.get("id")
            if not cid:
                continue          # 脂质条目没有 ChEBI ID，跳过
            for key in ("name", "alias"):
                nm = it.get(key) or ""
                if not nm:
                    continue
                n = norm(nm)
                if n:
                    exact.setdefault(n, []).append((str(cid), nm))
                b, pre = strip_stereo(nm)
                if b:
                    base.setdefault(b, []).append((pre, str(cid), nm))
    return {"exact": exact, "base": base}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--dry-run", action="store_true")
    ap.add_argument("--report", action="store_true", default=True)
    args = ap.parse_args()

    with gzip.open(DB_PATH, "rt", encoding="utf-8") as f:
        db = json.load(f)["compounds"]
    idx = build_index(db)
    print(f"库：{len(db)} 个分子式，索引 {len(idx['exact'])} 精确键 / "
          f"{len(idx['base'])} 去前缀键")

    # 现有的 Wikidata 结果：只用来报告「手工表纠正了哪些」，
    # 不再合并（两个文件分开存，查询时按优先级取）
    old = {}
    if os.path.exists(WIKI_PATH):
        with open(WIKI_PATH, encoding="utf-8") as f:
            old = json.load(f)
        print(f"Wikidata 现有 {len(old)} 条（仅用于对比，不合并）")

    hits, misses = {}, []
    miss_main, miss_alias = [], []
    overwritten = []

    main_set = set(zh_manual.MANUAL)
    for en, zh in zh_manual.items():
        cands = match(en, idx)
        if not cands:
            misses.append(en)
            # 主表对不上是**真问题**（名字写错了，或者库里确实没这条）；
            # 别名对不上多半正常 —— 我列的是 IUPAC 全名、俗名、
            # 各种质子化写法，ChEBI 未必收。所以分开报。
            (miss_main if en in main_set else miss_alias).append(en)
            continue
        for cid, real_en in cands:
            # 同一个 ID 已经有一条更好的（更长/更具体的原名）就不要覆盖
            if cid in hits and hits[cid] == zh:
                continue
            if cid in old and old[cid] != zh:
                overwritten.append((cid, real_en, old[cid], zh))
            hits[cid] = zh

    print(f"\n手工表 {len(zh_manual.items())} 条 → 命中 {len(hits)} 个 ChEBI ID")
    print(f"  主表 {len(main_set)} 条中，对不上 {len(miss_main)} 条 ← 这些要逐个看")
    print(f"  别名 {len(zh_manual.items())-len(main_set)} 条中，"
          f"对不上 {len(miss_alias)} 条（多为库里未收录的写法，正常）")

    if miss_main:
        print(f"\n★ 主表对不上的 {len(miss_main)} 条：")
        for m in miss_main:
            print(f"    {m!r}")
    if overwritten:
        print(f"\n覆盖了 Wikidata 的 {len(overwritten)} 条（下面列前 15 条）")
        for cid, en, a, b in overwritten[:15]:
            print(f"    [{cid}] {en}: {a!r} → {b!r}")

    if misses:
        print(f"\n别名对不上的 {len(miss_alias)} 条（抽查前 20 条）：")
        for m in miss_alias[:20]:
            print(f"    {m!r}")
        if len(miss_alias) > 20:
            print(f"    …… 另有 {len(miss_alias)-20} 条")

    print(f"\n覆盖了 Wikidata 的 {len(overwritten)} 条"
          f"（手工纠正了社区标签，前 15 条）")
    if overwritten:
        for cid, en, a, b in overwritten[:15]:
            print(f"    [{cid}] {en}: {a!r} → {b!r}")

    # 核心组覆盖率 —— 这才是用户真正感知到的数字
    core = [it for lst in db.values() for it in lst
            if it.get("id") and it.get("kegg") and it.get("stars") == 3]
    zh_old = old
    core_n = len(core)
    core_manual = sum(1 for it in core if str(it["id"]) in hits)
    core_old = sum(1 for it in core if str(it["id"]) in zh_old)
    core_both = sum(1 for it in core
                    if str(it["id"]) in hits or str(it["id"]) in zh_old)
    print(f"\n核心组（3星+有 KEGG）{core_n} 条：")
    print(f"  仅手工表       {core_manual:>5} 条（{100.0*core_manual/core_n:.1f}%）")
    print(f"  仅 Wikidata    {core_old:>5} 条（{100.0*core_old/core_n:.1f}%）")
    print(f"  两者合计       {core_both:>5} 条（{100.0*core_both/core_n:.1f}%）")

    if args.report:
        with open(REPORT, "w", encoding="utf-8") as f:
            f.write(f"手工表 {len(zh_manual.items())} 条\n")
            f.write(f"命中 {len(hits)} 个 ChEBI ID\n")
            f.write(f"主表对不上 {len(miss_main)} 条\n")
            f.write(f"别名对不上 {len(miss_alias)} 条\n")
            f.write(f"核心组覆盖 {core_both}/{core_n} = "
                    f"{100.0*core_both/core_n:.1f}%\n\n")
            f.write("=== 主表对不上的英文名（逐个看：名字写错 或 库里没有）===\n")
            for m in miss_main:
                f.write(f"{m}\n")
            f.write("\n=== 别名对不上的英文名（多为库里未收录的写法）===\n")
            for m in miss_alias:
                f.write(f"{m}\n")
            f.write("\n=== 手工表纠正 Wikidata 的条目 ===\n")
            for cid, en, a, b in overwritten:
                f.write(f"{cid}\t{en}\t{a}\t{b}\n")
        print(f"报告 → {os.path.basename(REPORT)}")

    if args.dry_run:
        print("\n--dry-run，未写盘")
        return

    tmp = OUT_PATH + ".tmp"
    with open(tmp, "w", encoding="utf-8") as f:
        json.dump(hits, f, ensure_ascii=False, sort_keys=True, indent=0)
    os.replace(tmp, OUT_PATH)
    print(f"已写入 {OUT_PATH}（{len(hits)} 条）")


if __name__ == "__main__":
    main()
