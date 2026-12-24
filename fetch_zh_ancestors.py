# -*- coding: utf-8 -*-
"""抓「祖先 ID」的中文名，用于沿父类回退。

为什么单独抓一次（2026-12-23）
============================
主抓取（fetch_zh_names.py）只抓**库里出现过的** ChEBI ID。但回退需要的是
**祖先的**中文名 —— 而祖先大多不在库里。

典型情况：
    CHEBI:4167  D-glucopyranose  ← 库里用这个，Wikidata 无中文
    CHEBI:17234 glucose          ← 祖先，Wikidata 有「葡萄糖」，但不在库里

只抓库里的 ID，就永远爬不到「葡萄糖」。

祖先只有 8900 个（vs 库里 9 万个），很快。而且祖先多是「氨基酸」「糖」
这类通用类名，Wikidata 覆盖率反而更高。

用法
----
    python fetch_zh_ancestors.py             # 抓全部祖先
    python fetch_zh_ancestors.py --resume

产出
----
    直接 merge 进 data/zh_labels.json（和主表放一起，
    因为对「查中文名」这件事来说，祖先和库内 ID 没有区别）
"""
import argparse
import gzip
import json
import os
import random
import sys
import time

import build_zh_fallback as FB
import fetch_zh_names as F

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, "data")
ZH = os.path.join(DATA, "zh_labels.json")


def collect_ancestors(depth=6):
    """库里所有 ChEBI ID 的祖先 ID 集合。"""
    terms = FB.load_obo()
    with gzip.open(os.path.join(DATA, "compounds.json.gz"), "rt",
                   encoding="utf-8") as f:
        db = json.load(f)["compounds"]
    own = set()
    for lst in db.values():
        for it in lst:
            if it.get("src") == "LM":
                continue
            c = str(it.get("id") or "")
            if c:
                own.add(c)

    anc = set()
    for c in own:
        seen = set()
        frontier = ["CHEBI:" + c]
        for _ in range(depth):
            nxt = []
            for node in frontier:
                for p in terms.get(node, {}).get("is_a", []):
                    if p in seen:
                        continue
                    seen.add(p)
                    anc.add(p.split(":")[1])
                    nxt.append(p)
            frontier = nxt
            if not frontier:
                break
    return anc, len(own)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--batch", type=int, default=150)
    ap.add_argument("--sleep", type=float, default=1.2)
    ap.add_argument("--resume", action="store_true")
    args = ap.parse_args()

    print("收集祖先 ID……", flush=True)
    anc, n_own = collect_ancestors()
    print(f"  库里 {n_own} 个 ID，祖先 {len(anc)} 个", flush=True)

    got = {}
    if os.path.exists(ZH):
        with open(ZH, encoding="utf-8") as f:
            got = json.load(f)
        print(f"  已有中文名 {len(got)} 条", flush=True)

    todo = sorted(anc - set(got.keys()))
    random.shuffle(todo)
    print(f"  待抓 {len(todo)} 个祖先", flush=True)
    if not todo:
        print("没有要抓的，退出")
        return

    proxy = F._proxy()
    print(f"代理：{proxy or '无'}", flush=True)

    batches = [todo[i:i + args.batch]
               for i in range(0, len(todo), args.batch)]
    print(f"{len(batches)} 批 × {args.batch}，单线程守 1 RPS", flush=True)

    t0 = time.time()
    done = 0
    last = t0
    for b in batches:
        got.update(F.fetch_batch(b, proxy))
        done += len(b)
        if time.time() - last >= 20:
            el = time.time() - t0
            print(f"  {done}/{len(todo)}　累计 {len(got)} 条"
                  f"　已用 {el/60:.1f} 分", flush=True)
            FB_ok = _merge_save(got)
            last = time.time()
        time.sleep(args.sleep)

    _merge_save(got)
    print(f"\n完成：中文表共 {len(got)} 条")


def _merge_save(got):
    tmp = ZH + ".tmp"
    with open(tmp, "w", encoding="utf-8") as f:
        json.dump(got, f, ensure_ascii=False, sort_keys=True)
    os.replace(tmp, ZH)
    return True


if __name__ == "__main__":
    main()
