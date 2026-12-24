# -*- coding: utf-8 -*-
"""从 Wikidata 抓 ChEBI 化合物的中文名。

为什么单独一个脚本（2026-12-23）
-------------------------------
ChEBI 和 LIPID MAPS 都不提供中文名（我查过官网页面、KEGG REST，
两处都只有英文 + IUPAC 名）。所以中文名只能从第三方补。

数据源：Wikidata
  - 许可 CC0，可商用，无署名负担
  - 通过 P683（ChEBI ID）反查实体，取 rdfs:label @zh
  - 实测覆盖率：有 KEGG 编号的常见代谢物 31%，冷门化合物 6%

⚠️ Wikidata 的中文标签**繁简混杂**（「蘇氨酸」「葉綠素a」「卡培他濱」
   都是繁体），需要 OpenCC 转简体。本脚本只负责抓，转换在 build 阶段做。

🚨 为什么用 curl 而不是 urllib（2026-12-23 踩了 17 分钟）
------------------------------------------------------
urllib 走 `ProxyHandler({'https': 'http://127.0.0.1:7892'})` 时，
对 HTTPS 目标做的是 CONNECT 隧道，但 Python 3.10 的 urllib 在
SSL 握手阶段直接超时（`_ssl.c:990 handshake operation timed out`），
换 `HTTPS_PROXY` 环境变量也一样。同一个代理 **curl 秒过**。
所以这里 subprocess 调 curl，不跟 urllib 的代理 bug 纠缠。

⚠️ 另一个坑：如果 HTTPS_PROXY 环境变量指向的端口没在监听
   （本机是 1170，但真实代理开在 7892），urllib 会去连一个死端口，
   报的错是 `[Errno 2] No such file or directory` —— 看起来像文件问题，
   实际是代理端口错。判断方法：读注册表 `Internet Settings\ProxyServer`。

⚠️ SPARQL 端点有限流：
   - 单批 >150 个 ID 会被掐（`Remote end closed connection`）
   - 连续请求要 sleep，太快会连续失败
   - 用 --resume 断点续传，中断了重跑不会白干

用法
----
    python fetch_zh_names.py                 # 抓全部（约 40 分钟）
    python fetch_zh_names.py --tier core     # 只抓有 KEGG 的
    python fetch_zh_names.py --resume        # 中断后接着跑

产出
----
    data/zh_labels.json      {"<chebi_id>": "<中文名>", ...}
    data/zh_labels.meta.json 抓取时间、覆盖情况
"""
import argparse
import concurrent.futures as cf
import gzip
import json
import os
import random
import re
import shutil
import subprocess
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, "data")
OUT = os.path.join(DATA, "zh_labels.json")
META = os.path.join(DATA, "zh_labels.meta.json")

EP = "https://query.wikidata.org/sparql"
UA = ("S-005-formula-finder/0.1 "
      "(LC-MS formula finder; research use)")

Q_TPL = """SELECT ?chebi ?zhLabel ?enLabel ?item WHERE {
  VALUES ?chebi { %s }
  ?item wdt:P683 ?chebi .
  OPTIONAL { ?item rdfs:label ?zhLabel FILTER(lang(?zhLabel) = "zh") }
  OPTIONAL { ?item rdfs:label ?enLabel FILTER(lang(?enLabel) = "en") }
}"""


def _curl():
    """找到可用的 curl。Windows 自带 curl.exe（Win10 1803+）。"""
    for cand in (shutil.which("curl"), r"C:\Windows\System32\curl.exe"):
        if cand and os.path.exists(cand):
            return cand
    raise SystemExit("找不到 curl，这个脚本依赖它（见文件头说明）")


CURL = _curl()


def _proxy():
    """读系统代理。

    优先注册表（最可靠），其次环境变量。
    ⚠️ 环境变量里的 HTTPS_PROXY 可能是错的（本机是 1170，真实是 7892），
       所以注册表优先。
    """
    try:
        import winreg
        k = winreg.OpenKey(winreg.HKEY_CURRENT_USER,
                           r"Software\Microsoft\Windows\CurrentVersion"
                           r"\Internet Settings")
        enable, _ = winreg.QueryValueEx(k, "ProxyEnable")
        if enable:
            server, _ = winreg.QueryValueEx(k, "ProxyServer")
            return "http://" + server.split(";")[0].strip()
    except Exception:
        pass
    return None


def load_chebi_ids(tier="all"):
    """从 compounds.json.gz 里取要翻译的 ChEBI ID。

    tier:
      core —— 有 KEGG 编号（自然界常见，31% 有中文）
      all  —— 全部 ChEBI 记录（含冷门，6% 有中文）

    返回 {id: 英文名}，英文名用于裁决多候选（见 resolve_candidates）。
    """
    with gzip.open(os.path.join(DATA, "compounds.json.gz"), "rt",
                   encoding="utf-8") as f:
        db = json.load(f)["compounds"]
    out = {}
    for lst in db.values():
        for it in lst:                       # 全部，不只是主角
            if it.get("src") == "LM":
                continue                     # 脂质没有 ChEBI ID
            cid = it.get("id")
            if not cid:
                continue
            if tier == "core" and not it.get("kegg"):
                continue
            cid = str(cid)
            # 同一个 ID 可能有多条记录，英文名取最长的那条
            # （短名可能是 `glucose` 而长名是 `D-glucopyranose`，后者更有辨识度）
            nm = it.get("name") or ""
            if len(nm) > len(out.get(cid, "")):
                out[cid] = nm
    return out


def _norm(s):
    """英文名归一化：小写、去立体前缀、去连字符/下划线、压缩空格。

    ChEBI 用 `L-asparagine`，Wikidata 可能写 `L-Asparagine` 或 `L asparagine`，
    归一化后才能比较。

    🚨 还要去掉 D-/L-/(R)-/(S)- 这类立体化学前缀（2026-12-23）
    --------------------------------------------------------
    ChEBI 的 `D-glucose` 和 Wikidata 的 `glucose` 指的是同一个物质的具体
    对映体/统称，中文名都是「葡萄糖」。不去前缀的话：
        _norm('D-glucose') = 'd glucose'
        _norm('glucose')   = 'glucose'
    前缀匹配判断 `'d glucose'.startswith('glucose')` → False，
    白白漏掉一批本可以补上的名字。

    ⚠️ 但去前缀只用于**归一化比较**，不用于显示 —— 显示时 `D-葡萄糖`
       和 `葡萄糖` 是两回事，不能混。
    """
    s = (s or "").lower().strip()
    s = re.sub(r"[-_\u2010-\u2015]", " ", s)
    # 去 D- / L- / dl- / (±)- 这类前缀（此时已变成空格分隔）
    s = re.sub(r"^(?:[dl]|dl|\(\s*[rs]\s*\)|\(\s*[0-9]*[rs]\s*\))\s+", "", s)
    s = re.sub(r"\s+", " ", s)
    return s.strip()


def fetch_batch(batch, proxy, retries=5):
    """一次 SPARQL 查询。返回 {chebi_id: [(english, chinese), ...]}。

    🚨 返回的是**候选列表**而不是单个名字（2026-12-23）
    ------------------------------------------------
    一个 ChEBI ID 在 Wikidata 上可能对应多个实体。实测：

        CHEBI:17196  →  Q419802   trimethylamine oxide  「氧化三甲胺」
                     →  Q29519883 L-Asparagine          「L-天冬酰胺」

    第一版直接取 bindings 里第一条，结果 **L-天冬酰胺被标成「氧化三甲胺」**
    —— 一个氨基酸变成肠道代谢物，这是不能接受的错误。

    所以这里把候选全带回来，由调用方用库里的英文名裁决
    （见 resolve_candidates）。

    ⚠️ HTTP 429 必须认清
    -------------------
    Wikidata SPARQL 限流 **1 RPS**，超了返回 429，响应体是一整个 HTML
    错误页而不是 JSON。如果只按「json 解析失败」处理，会把限流当成网络
    故障，重试几次就丢掉整批 150 个 ID。实测 6 路并发时 85 批丢了 20 多批
    （覆盖率从 31% 掉到 22%）。所以专门检测 429 并指数退避。
    """
    vals = " ".join('"%s"' % x for x in batch)
    cmd = [CURL, "-sS", "-m", "90", "-G", EP,
           "--data-urlencode", "query=" + (Q_TPL % vals),
           "--data-urlencode", "format=json",
           "-H", f"User-Agent: {UA}",
           "-w", "\n__HTTP%{http_code}__"]
    if proxy:
        cmd += ["--proxy", proxy]

    for k in range(retries):
        try:
            p = subprocess.run(cmd, capture_output=True, timeout=120)
            raw = p.stdout.decode("utf-8", "ignore")
            if "__HTTP429__" in raw or "429, Please respect" in raw:
                wait = 10 * (2 ** k)
                print(f"     限流（429），等 {wait}s 后重试"
                      f"（第 {k+1}/{retries} 次）", flush=True)
                time.sleep(wait)
                continue
            if p.returncode != 0:
                raise RuntimeError(p.stderr.decode("utf-8", "ignore")[:120])
            body = raw.split("\n__HTTP")[0]
            j = json.loads(body)
            out: dict[str, list] = {}
            for b in j["results"]["bindings"]:
                cid = b["chebi"]["value"]
                zh = b["zhLabel"]["value"] if "zhLabel" in b else ""
                en = b.get("enLabel", {}).get("value", "")
                out.setdefault(cid, [])
                if zh:
                    out[cid].append((en, zh))
            return out
        except Exception as e:
            if k == retries - 1:
                print(f"     放弃这批（{len(batch)} 个）：{e}", flush=True)
                return {}
            time.sleep(3 * (k + 1))
    return {}


def resolve_candidates(cands, expected_en):
    """从多个候选里挑出和 ChEBI 英文名一致的那个中文名。

    cands: [(english, chinese), ...]
    expected_en: 库里记的 ChEBI 英文名（裁决依据）

    返回中文名；无一致项返回 ""（宁可缺，不可错）。

    ⚠️ 只有一个候选时也要检查！实测有「CHEBI:17115 唯一候选是丝氨酸」
       这种张冠李戴的情况（Wikidata 的 P683 标错了）。
       所以单候选也走归一化比对。
    """
    if not cands:
        return ""
    want = _norm(expected_en)
    for en, zh in cands:
        if _norm(en) == want:
            return zh
    # 精确不中时，试「一方是另一方的前缀」（`D-glucose` vs `glucose`）
    for en, zh in cands:
        a, b = _norm(en), want
        if a and b and (a.startswith(b) or b.startswith(a)):
            return zh
    return ""


def _save(got):
    os.makedirs(DATA, exist_ok=True)
    tmp = OUT + ".tmp"
    with open(tmp, "w", encoding="utf-8") as f:
        json.dump(got, f, ensure_ascii=False, sort_keys=True)
    os.replace(tmp, OUT)
    with open(META, "w", encoding="utf-8") as f:
        json.dump({
            "source": "Wikidata (CC0)",
            "property": "P683 (ChEBI ID) → rdfs:label @zh",
            "built": time.strftime("%Y-%m-%d %H:%M"),
            "n_labels": len(got),
            "note": ("Wikidata 中文标签繁简混杂，使用前需 OpenCC 转简体。"
                     "没有标签的化合物不补译 —— 宁可显示英文名，"
                     "也不要编一个可能是错的中文名。"),
        }, f, ensure_ascii=False, indent=2)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--tier", default="all", choices=["all", "core"])
    ap.add_argument("--batch", type=int, default=150,
                    help="每批 ID 数。100~150 时单批约 1.5 秒")
    ap.add_argument("--workers", type=int, default=1,
                    help="并发数。⚠️ Wikidata 限流 1 RPS，"
                         "并发 >1 会持续吃 429（实测 6 路时丢 20%%）")
    ap.add_argument("--sleep", type=float, default=1.2,
                    help="每批之间的间隔秒数。1.2 刚好卡在 1 RPS 限流内")
    ap.add_argument("--resume", action="store_true")
    args = ap.parse_args()

    ids = load_chebi_ids(args.tier)
    print(f"待查 ChEBI ID：{len(ids)}（tier={args.tier}）", flush=True)

    got = {}
    if args.resume and os.path.exists(OUT):
        with open(OUT, encoding="utf-8") as f:
            got = json.load(f)
        print(f"续传：已有 {len(got)} 条", flush=True)

    todo = [x for x in ids if x not in got]
    random.shuffle(todo)             # 打散：万一半途断了，覆盖不会偏
    print(f"还需查询 {len(todo)} 条", flush=True)

    proxy = _proxy()
    print(f"代理：{proxy or '无（直连）'}", flush=True)

    batches = [todo[i:i + args.batch]
               for i in range(0, len(todo), args.batch)]
    print(f"共 {len(batches)} 批 × {args.batch} 个，"
          f"{args.workers} 路并发", flush=True)

    skipped_mismatch = 0

    def absorb(cands_by_id):
        """把一批候选按英文名裁决后并入 got。返回跳过的数量。"""
        nonlocal skipped_mismatch
        n = 0
        for cid, cands in cands_by_id.items():
            zh = resolve_candidates(cands, ids.get(cid, ""))
            if zh:
                got[cid] = zh
            elif cands:
                # 有候选但一个都对不上英文名 —— 说明 Wikidata 的 P683
                # 映射有问题，宁可不要
                n += 1
        return n

    t0 = time.time()
    done = 0
    last_save = t0
    with cf.ThreadPoolExecutor(max_workers=args.workers) as ex:
        futs = {ex.submit(fetch_batch, b, proxy): len(b) for b in batches}
        for fut in cf.as_completed(futs):
            try:
                skipped_mismatch += absorb(fut.result())
            except Exception as e:
                print(f"     批次异常：{e}", flush=True)
            done += futs[fut]
            now = time.time()
            # 每 20 秒报一次进度（逐批打印会刷屏）
            if now - last_save >= 20 or done >= len(todo):
                el = now - t0
                speed = done / max(el, 1)
                eta = (len(todo) - done) / max(speed, 1e-6)
                print(f"  {done}/{len(todo)}　查到 {len(got)} 条"
                      f"（{len(got)/max(len(ids),1)*100:.1f}%）"
                      f"　英文名不符跳过 {skipped_mismatch}"
                      f"　已用 {el/60:.1f} 分，预计还要 {eta/60:.1f} 分",
                      flush=True)
                _save(got)
                last_save = now
            # 单线程时主动 sleep 卡限流；多线程时靠 429 退避
            if args.workers <= 1:
                time.sleep(args.sleep)

    _save(got)
    print(f"\n完成：{len(got)} 条中文名 → {OUT}")
    print(f"覆盖 {len(got)/max(len(ids),1)*100:.1f}%"
          f"（{len(got)}/{len(ids)}）")
    if skipped_mismatch:
        print(f"因「Wikidata 英文名与 ChEBI 不符」跳过 {skipped_mismatch} 条"
              f"（这些是 Wikidata 的 P683 映射错误，不能信）")
    print(f"总耗时 {(time.time()-t0)/60:.1f} 分钟")


if __name__ == "__main__":
    main()
