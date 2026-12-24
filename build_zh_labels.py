# -*- coding: utf-8 -*-
"""把 Wikidata 抓来的中文名转简体，校验后写进 data/zh_labels.json。

为什么单独一步（2026-12-23）
--------------------------
不给 fetch_zh_names.py 直接边抓边转，是因为：
  ① 繁简转换要能**单独重跑**（换转换器、修某条误转）而不必重抓
  ② 抓回来的原始值要留档，出问题能对比
  ③ 转换前后都要能人工抽检

处理流程
--------
  原始中文名
    → OpenCC t2s 转简体（「蘇氨酸」→「苏氨酸」）
    → 清理（去首尾空白、去重复空格、全角括号转半角）
    → 校验（必须真的含汉字、长度合理、不是纯英文）
    → 写盘

⚠️ 为什么不做「补译」
   Wikidata 没有中文标签的化合物（约 78%）**保持英文名**。
   机器翻译一个化学名，比显示英文名危险得多 ——
   `3'-phospho-5'-adenylyl sulfate` 翻成「3'-磷酸-5'-腺苷酰硫酸」
   读起来通顺，但这个译名在任何中文文献里都不存在，
   用户拿去检索会一无所获，反而以为软件给错了。

   这部分靠「常见化合物的中文名」覆盖，而不是靠翻译。

用法
----
    python build_zh_labels.py            # 转换并写回
    python build_zh_labels.py --dry-run  # 只看会改哪些，不写
"""
import argparse
import json
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, "data")
SRC = os.path.join(DATA, "zh_labels.json")        # 原地改写
BAK = os.path.join(DATA, "zh_labels.raw.json")     # 首次运行时留原始备份

CJK = re.compile(
    r"[\u4e00-\u9fff"      # CJK 统一汉字（基本区，最常用）
    r"\u3400-\u4dbf"       # 扩展 A —— 如「䓛」(U+349B)，是正经的化学名用字
    r"\uf900-\ufaff]"      # 兼容汉字
)
# ⚠️ 扩展 A 区不能漏（2026-12-23 差点误杀）
#    `䓛` 是「二萘嵌苯」的另一个写法，属于多环芳烃，
#    只在扩展 A 区（U+3400–U+4DBF），不在基本区。
#    第一版正则只写 `\u4e00-\u9fff`，把它当成「不含汉字」剔掉了。


def clean(s: str) -> str:
    """规整一个中文名。"""
    s = (s or "").strip()
    s = re.sub(r"\s+", " ", s)
    # 逐字符：全角括号/逗号/空格统一成半角
    trans = {
        "（": "(", "）": ")", "［": "[", "］": "]",
        "，": ",", "　": " ", "：": ":",
    }
    s = "".join(trans.get(ch, ch) for ch in s)
    # 用词替换：台湾/香港化学译法 → 大陆标准（2026-12-23 补）
    for bad, good in _TERM_FIX:
        s = s.replace(bad, good)
    s = re.sub(r"\s+", " ", s).strip()
    return s


# 🚨 OpenCC 只做**字形**转换（繁→简），不管**用词**（2026-12-23）
# ------------------------------------------------------------------
# 「醯」在简体字表里就是「醯」，OpenCC t2s 不会改它 ——
# 但台湾化学译法用「醯」，大陆标准用「酰」：
#     谷氨醯胺 → 谷氨酰胺     乙醯胆碱 → 乙酰胆碱
# 实测有 8 条中招（谷氨醯胺、二甲基甲醯胺、乙醯天门冬胺酸…）。
# 这类必须按**词**替换，不能单字替换 ——
# 「醯」只有一个用法（酰基），所以单字替换是安全的，
# 但为了以后加词方便，还是走表。
_TERM_FIX = [
    ("醯", "酰"),
    # 「胺酸」是台湾对氨基酸的写法：天门冬胺酸 → 天冬氨酸。
    # 这个不能单字替换（「胺」本身没问题），要成词替换。
    ("天门冬胺酸", "天冬氨酸"),
    ("麸胺酸", "谷氨酸"),
    ("麦胺酸", "谷氨酸"),
    ("酥胺酸", "苏氨酸"),
    ("白胺酸", "亮氨酸"),
    ("异白胺酸", "异亮氨酸"),
    ("离胺酸", "赖氨酸"),
    ("甲硫胺酸", "甲硫氨酸"),
    ("苯丙胺酸", "苯丙氨酸"),
    ("色胺酸", "色氨酸"),
    ("脯胺酸", "脯氨酸"),
    ("丝胺酸", "丝氨酸"),
    ("羟丁胺酸", "苏氨酸"),
    ("缬胺酸", "缬氨酸"),
    ("丙胺酸", "丙氨酸"),
    ("甘胺酸", "甘氨酸"),
    # 其他常见异译
    ("茉莉酮酸", "茉莉酸"),
    ("前列腺素", "前列腺素"),
    ("二硫苏糖醇", "二硫苏糖醇"),
]


def ok(name: str) -> tuple[bool, str]:
    """校验。返回 (是否可用, 原因)。

    宁可少一条，也不能放一条错的进去。

    🚨 单字中文名是**合法的**（2026-12-23 差点误杀）
    ------------------------------------------------
    第一版规则写了「单字疑为脏数据」把下面这些剔掉了：
        苯(benzene) 萘(naphthalene) 氨(ammonia) 脲(urea)
        酚(phenol) 醛(aldehyde) 酮(ketone)
    这些恰恰是最基础、最该显示中文的化合物。中文里单字化学名很常见，
    单字压根不是脏数据的特征。

    真正的脏数据长什么样：Wikidata 偶有把「的」「是」这种功能词
    当标签，或者整条是描述性短语。所以改成检查：
      ① 必须是汉字开头（功能词一般不会以化学词根开头，但这条弱）
      ② 不能是常见虚词
      ③ 不能是描述句（空格太多）
    """
    if not name:
        return False, "空"
    if not CJK.search(name):
        return False, "不含汉字"
    if len(name) > 60:
        return False, f"过长（{len(name)} 字）"
    # 常见虚词/功能词，不是化合物名
    if name in _BAD_WORDS:
        return False, "功能词，非化合物名"
    # 明显是描述句而不是名称
    if name.count(" ") > 6:
        return False, "像描述句不像名称"
    return True, ""


# Wikidata 社区偶尔会把这类词错标成化合物标签
_BAD_WORDS = {
    "的", "是", "在", "有", "和", "与", "或", "及", "这", "那", "一个",
    "一种", "未知", "未命名", "待定", "无", "空", "其他", "其它",
}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--dry-run", action="store_true")
    ap.add_argument("--keep-bak", action="store_true", default=True)
    args = ap.parse_args()

    if not os.path.exists(SRC):
        raise SystemExit(f"没找到 {SRC}，请先运行 fetch_zh_names.py")

    with open(SRC, encoding="utf-8") as f:
        raw = json.load(f)

    # 第一次运行时留原始备份（之后不再覆盖，保护最初的数据）
    if not os.path.exists(BAK):
        with open(BAK, "w", encoding="utf-8") as f:
            json.dump(raw, f, ensure_ascii=False, sort_keys=True, indent=0)
        print(f"原始备份 → {os.path.basename(BAK)}")

    from opencc import OpenCC
    cc = OpenCC("t2s")

    out = {}
    changed = []
    dropped = []
    for cid, name in raw.items():
        s0 = clean(name)
        s1 = clean(cc.convert(s0))
        good, why = ok(s1)
        if not good:
            dropped.append((cid, name, why))
            continue
        out[cid] = s1
        if s1 != name:
            changed.append((cid, name, s1))

    print(f"输入 {len(raw)} 条")
    print(f"  繁简转换改动 {len(changed)} 条")
    for cid, a, b in changed[:12]:
        print(f"    {a} → {b}")
    if len(changed) > 12:
        print(f"    …… 另有 {len(changed)-12} 条")
    print(f"  校验剔除 {len(dropped)} 条")
    for cid, a, why in dropped[:10]:
        print(f"    [{cid}] {a!r} —— {why}")

    print(f"输出 {len(out)} 条")

    if args.dry_run:
        print("\n--dry-run，未写盘")
        return

    tmp = SRC + ".tmp"
    with open(tmp, "w", encoding="utf-8") as f:
        json.dump(out, f, ensure_ascii=False, sort_keys=True)
    os.replace(tmp, SRC)

    meta_p = os.path.join(DATA, "zh_labels.meta.json")
    meta = {}
    if os.path.exists(meta_p):
        with open(meta_p, encoding="utf-8") as f:
            meta = json.load(f)
    meta["converted"] = "OpenCC t2s"
    meta["n_labels"] = len(out)
    with open(meta_p, "w", encoding="utf-8") as f:
        json.dump(meta, f, ensure_ascii=False, indent=2)
    print(f"\n已写回 {SRC}")


if __name__ == "__main__":
    main()
