# -*- coding: utf-8 -*-
"""沿 ChEBI 本体向上补中文名。

为什么需要这一步（2026-12-23）
=============================
Wikidata 的中文标签只挂在**某一个** ChEBI ID 上，而同一个物质在 ChEBI 里
常常有多个条目，我们库里用的不一定是有标签的那个。实测：

    CHEBI:17234  glucose           → 葡萄糖  ✅
    CHEBI:4167   D-glucopyranose   → 无      ❌（库里用的就是这个）
    CHEBI:15824  D-fructose        → 无      ❌
    CHEBI:4208   D-mannopyranose   → 甘露糖  ✅（这个恰好有）

结果就是「葡萄糖、果糖没中文名，甘露糖有」这种看起来毫无道理的现象。

解法：ChEBI 本体里 `D-glucopyranose is_a D-glucose is_a glucose`，
      沿 is_a 往上爬，爬到有中文名的祖先就用它。

⚠️ 怎么标才不会误导
----------------
不能直接把祖先的名字当成后代的名字写上去 —— `D-glucopyranose`
和 `glucose` 在化学上不是一回事（一个是具体环式，一个是基团统称）。
所以回退来的名字一律**加后缀标记**，并且记下是「沿哪个祖先补的」：

    葡萄糖（类名）        ← 标了「类名」，用户知道这是上位词
    tooltip 里写：由 CHEBI:17234 glucose（葡萄糖）上溯得到

宁可标注得啰嗦，也不能让用户以为 `D-glucopyranose` 就该叫「葡萄糖」。

用法
----
    python build_zh_fallback.py            # 生成 data/zh_fallback.json
    python build_zh_fallback.py --report   # 只看能补多少，不写盘

产出
----
    data/zh_fallback.json
        {"<chebi_id>": {"zh": "葡萄糖", "from": "17234", "kind": "ancestor"}}
"""
import argparse
import gzip
import json
import os
import re

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, "data")
OBO = os.path.join(DATA, "_chebi", "chebi_lite.obo.gz")
ZH = os.path.join(DATA, "zh_labels.json")
OUT = os.path.join(DATA, "zh_fallback.json")

# 往上爬的最大层数。实测 glucose 家族 3 层就够；
# 给到 6 是为了 `D-glucopyranose → D-glucose → glucose → ...` 这种长链。
MAX_DEPTH = 6

# 这些父类太泛，拿它的名字当后代的名字没有信息量
# （「有机氧分子」对 NAD+ 毫无帮助）
#
# 🚨 光靠这个黑名单远远不够（2026-12-23 实测）
# -----------------------------------------
# 第一版只排除化学上最顶层的 15 个类，跑出来补了 78096 条（89.3%），
# 但抽样一看全是垃圾：
#     nivazol        → 甾体        （它是甾体类的一个具体药物）
#     Phe-Phe-Met    → 三肽        （它是具体的三肽）
#     quercetin-7-O-glucoside → 多酚
# 这类名字**比没有更糟** —— 用户看到「甾体」会以为化合物就叫这个。
#
# 所以真正的过滤条件不是黑名单，而是**语义等价性**：
# 只有当父类名和后代名表示同一物质时才能用（见 is_equivalent）。
# 黑名单只是第一道粗筛。
TOO_GENERIC = {
    "CHEBI:24431",   # chemical entity
    "CHEBI:23367",   # molecular entity
    "CHEBI:36962",   # monoatomic entity
    "CHEBI:33250",   # atom
    "CHEBI:33822",   # organic material
    "CHEBI:78675",   # fundamental metabolite
    "CHEBI:25367",   # molecule
    "CHEBI:33595",   # cyclic compound
    "CHEBI:50860",   # organic molecular entity
    "CHEBI:72695",   # organic molecule
    "CHEBI:36586",   # carbonyl compound
    "CHEBI:35701",   # ester
    "CHEBI:35352",   # carboxylic acid
    "CHEBI:33575",   # carboxylic acid anion
    "CHEBI:25697",   # organic anion
    "CHEBI:29067",   # carboxylic acid anion
    # —— 第二版补充：实测套用次数最多的那些类别名 ——
    "CHEBI:47923",   # tripeptide       （套了 4408 个）
    "CHEBI:22563",   # anion            （3220）
    "CHEBI:5686",    # heterocyclic     （2607）
    "CHEBI:32988",   # amide            （2086）
    "CHEBI:24400",   # glycoside        （2063）
    "CHEBI:26935",   # terpenoid        （1829）
    "CHEBI:25000",   # lactone          （1675）
    "CHEBI:33655",   # aromatic compound（1573）
    "CHEBI:35618",   # aromatic ether   （1314）
    "CHEBI:35293",   # bicyclic         （1308）
    "CHEBI:24828",   # indoles          （1284）
    "CHEBI:16670",   # peptide          （1277）
    "CHEBI:33308",   # carboxylic ester （1113）
    "CHEBI:33261",   # organosulfur     （1101）
    "CHEBI:46761",   # dipeptide        （956）
    "CHEBI:33853",   # phenols          （868）
    "CHEBI:36916",   # cation           （838）
    "CHEBI:25676",   # oligopeptide     （824）
    "CHEBI:25106",   # macrolide        （812）
    "CHEBI:17087",   # ketone           （770）
}


def is_equivalent(child_en: str, parent_en: str) -> bool:
    """父类和后代是不是**同一个物质的不同叫法**。

    只放行这一种情况：父类名是后代名的「主干」——
    也就是后代名去掉立体化学/水合/电荷修饰后，和父类名一致。

    例子（放行）：
        D-glucopyranose   ← glucose       —— `glucopyranose` 去掉 D- 就是
                                             glucopyranose，不对，这个不放行
        D-glucose         ← glucose       ✅ 去掉 D- 完全一致
        L-tyrosine        ← tyrosine      ✅
        (S)-lactate       ← lactate       ✅
        adenosine 5'-monophosphate ← AMP  ❌ 缩写不算

    例子（拒绝）：
        nivazol           ← steroid       ❌ 完全不同
        Phe-Phe-Met       ← tripeptide    ❌ 完全不同
        quercetin-7-O-glucoside ← polyphenol ❌

    ⚠️ 这个判据**故意保守**。宁可少补几百条，也不能让用户看到
       「nivazol = 甾体」这种错误。
    """
    a = _strip(child_en)
    b = _strip(parent_en)
    if not a or not b:
        return False
    return a == b


# 立体化学前缀 / 电荷 / 水合，统统去掉再比较
_STRIP_RE = re.compile(
    r"^(\(?[0-9]?[RSENZarsenz]+\)?-)|"       # (S)- / (2R)- / D- / L-
    r"(\((?:[0-9]+[RSENZrsenz](?:,[0-9]*[RSENZrsenz])*)\))|"
    r"\s*\((?:[0-9]*[RSENZrsenz])\)",
)


def _strip(name: str) -> str:
    """名字归一化：去掉立体前缀、正负电荷、首尾空白，转小写。"""
    s = (name or "").strip().lower()
    # 去掉 D- / L- / (±)- / (R)- / (2S,3R)- 这类前缀
    s = re.sub(r"^\(?\s*[dlrsenz]{1,2}[,\s]*[0-9rsenz,]*\s*\)?-", "", s)
    s = re.sub(r"^\([^)]*\)-", "", s)
    # 去掉电荷标记
    s = re.sub(r"\((?:\d*[+-]|−)\)$", "", s)
    s = re.sub(r"[+-]$", "", s)
    # 去掉水合/盐酸盐这类后缀
    s = re.sub(r"\s*(monohydrate|dihydrate|hydrate|hydrochloride|salt)$", "",
               s)
    return s.strip()


def load_obo():
    """解析 chebi_lite.obo，返回 {chebi_id: {"name":..., "is_a":[...]}}。

    ⚠️ 只解析 [Term] 段，[Typedef] 段跳过 —— 否则会把关系定义当成化合物。
    """
    terms: dict[str, dict] = {}
    cur = None
    in_term = False
    with gzip.open(OBO, "rt", encoding="utf-8", errors="ignore") as f:
        for line in f:
            line = line.rstrip("\n")
            if line == "[Term]":
                in_term = True
                cur = None
                continue
            if line.startswith("[") and line != "[Term]":
                in_term = False
                cur = None
                continue
            if not in_term:
                continue
            if line.startswith("id: CHEBI:"):
                cur = line[4:].strip()
                terms[cur] = {"name": "", "is_a": []}
            elif cur is None:
                continue
            elif line.startswith("name: "):
                terms[cur]["name"] = line[6:].strip()
            elif line.startswith("is_a: CHEBI:"):
                # 格式：`is_a: CHEBI:17351 ! D-glucose`
                m = re.match(r"is_a:\s*(CHEBI:\d+)", line)
                if m:
                    terms[cur]["is_a"].append(m.group(1))
    return terms


def walk_up(terms, cid, zh, depth=0, seen=None):
    """从 cid 的父类开始往上找，返回第一个有中文名的 (祖先id, 中文名)。

    🚨 这里有个极易写错的点（2026-12-23，第一版补到 0 条）
    ----------------------------------------------------
    第一版写成「收集父类 → 下一轮再检查有没有中文名」，结果漏掉了
    **直接父类就有中文名**的情况：`D-glucose is_a glucose`，
    glucose 有中文名，但它是在「下一轮」才被检查的，
    而那一轮只检查它的 is_a，不再回头看它自己。

    正确做法：**发现父类的那一刻就检查**，命中立刻返回。
    这是广度优先，保证拿到最近的那个有名字的祖先
    （`D-glucopyranose → D-glucose → glucose` 拿到 glucose 的「葡萄糖」，
     而不是继续爬到「单糖」这种更泛的类）。

    ⚠️ 广度优先而不是深度优先：`D-glucopyranose` 的父类有
       `D-glucose` 和 `glucopyranose` 两个分支，深度优先可能先钻进
       `glucopyranose` 那条更泛的路。逐层扫描才是「最近的祖先优先」。
    """
    if seen is None:
        seen = set()
    frontier = [cid]
    for _ in range(depth or MAX_DEPTH):
        nxt = []
        for node in frontier:
            for p in terms.get(node, {}).get("is_a", []):
                if p in seen:
                    continue
                seen.add(p)
                if p in TOO_GENERIC:
                    continue
                # ★ 关键：加入 frontier 的同一刻就检查，不等下一轮
                #
                # 🚨 查 zh 必须用**去掉 CHEBI: 前缀**的裸 ID（2026-12-23）
                #    zh_labels.json 的 key 是 `"17234"`，
                #    而 OBO 里是 `"CHEBI:17234"` —— 直接 `p in zh` 永远 False，
                #    这就是第一版补到 0 条的真凶（不是遍历逻辑的问题）。
                bare = p.split(":")[-1]
                if bare in zh:
                    # 🚨 命中还不够，必须确认「父类 = 后代」这个物质同一性
                    #    （2026-12-23 教训：不判这一条，`nivazol` 会变成「甾体」）
                    kid_en = terms.get(cid, {}).get("name", "")
                    par_en = terms.get(p, {}).get("name", "")
                    if is_equivalent(kid_en, par_en):
                        return p, zh[bare]
                    # 不等价就继续往上爬 —— 也许更上面的祖先反而更合适
                nxt.append(p)
        if not nxt:
            break
        frontier = nxt
    return None, None


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--report", action="store_true")
    ap.add_argument("--depth", type=int, default=MAX_DEPTH)
    args = ap.parse_args()

    for p in (OBO, ZH):
        if not os.path.exists(p):
            raise SystemExit(f"缺文件：{p}")

    print("解析 ChEBI 本体……", flush=True)
    terms = load_obo()
    print(f"  条目 {len(terms)} 个", flush=True)

    with open(ZH, encoding="utf-8") as f:
        zh = json.load(f)
    print(f"已有中文名 {len(zh)} 条", flush=True)

    # 需要补的：库里出现过、但 zh 里没有的 ChEBI ID
    with gzip.open(os.path.join(DATA, "compounds.json.gz"), "rt",
                   encoding="utf-8") as f:
        db = json.load(f)["compounds"]
    need = set()
    for lst in db.values():
        for it in lst:
            if it.get("src") == "LM":
                continue
            cid = str(it.get("id") or "")
            if cid and cid not in zh:
                need.add(cid)
    print(f"库里缺中文名的 ID {len(need)} 个", flush=True)

    out = {}
    for i, cid in enumerate(need, 1):
        anc, name = walk_up(terms, "CHEBI:" + cid, zh, args.depth)
        if anc and name:
            out[cid] = {"zh": name, "from": anc.split(":")[1],
                        "kind": "ancestor"}
        if i % 2000 == 0:
            print(f"  处理 {i}/{len(need)}，已补 {len(out)}", flush=True)

    print(f"\n沿父类补到 {len(out)} 条"
          f"（占缺口 {len(out)/max(len(need),1)*100:.1f}%）")

    # 抽几个看看补得对不对
    print("\n抽样检查：")
    shown = 0
    for cid, v in out.items():
        nm = terms.get("CHEBI:" + cid, {}).get("name", "")
        if not nm:
            continue
        print(f"  {nm:44s} ← {v['zh']}（来自 CHEBI:{v['from']} "
              f"{terms.get('CHEBI:'+v['from'], {}).get('name','')}）")
        shown += 1
        if shown >= 15:
            break

    if args.report:
        print("\n--report，未写盘")
        return

    with open(OUT, "w", encoding="utf-8") as f:
        json.dump(out, f, ensure_ascii=False, sort_keys=True)
    print(f"\n已写 {OUT}")


if __name__ == "__main__":
    main()
