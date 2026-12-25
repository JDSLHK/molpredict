"""端到端验证：真实 blank + 样品，确认可比性闸门在真实文件上生效。

⚠️ 这两份数据不是同期采集的（泰哥明确说过），所以这里验的是
   「闸门能不能识别出这件事」，不是「判定对不对」。
"""
import pollution as P
import spectra

SAMPLE = "testdata/QC-1_POS.mzXML"
BLANK = "testdata/Blk_01_POS.mzML"


def main():
    se = spectra.extract_eic(SAMPLE, 114.0662, tol_da=0.0007)
    be = spectra.extract_eic(BLANK, 114.0662, tol_da=0.0007)

    print("=" * 74)
    print("可比性检查（真实文件）")
    print("=" * 74)
    c = P.check_comparable(se, be)
    print(f"  样品梯度 {c['sample_span']:.2f} min   空白梯度 {c['blank_span']:.2f} min")
    print(f"  相对差 {c['span_diff']*100:.1f}%   判成可比 = {c['ok']}")
    for r in c["reasons"]:
        print(f"    · {r}")

    print()
    print("=" * 74)
    print("diagnose(blank_path=...) 在真实文件上的表现")
    print("=" * 74)
    r = P.diagnose(SAMPLE, 114.0662, mode="POS", blank_path=BLANK)
    print(f"  判定     {r['verdict']} / {r['confidence']}")
    print(f"  证据等级 {r['evidence']}")
    b = r.get("blank") or {}
    print(f"  空白状态 {b.get('state')}")
    print(f"  confirmed={r.get('blank_confirmed')}  "
          f"overturned={r.get('blank_overturned')}")
    print(f"  blank_title = {r.get('blank_title')}")
    print()
    print("  理由：")
    for i, t in enumerate(r["reasons"], 1):
        print(f"    {i}. {t[:96]}")

    print()
    print("=" * 74)
    print("断言")
    print("=" * 74)
    ok = True
    if b.get("state") != "incomparable":
        print("  ✗ 这两份不同梯度的数据没被判成不可比")
        ok = False
    else:
        print("  ✓ 不同梯度的数据被判成 incomparable")
    if r.get("blank_confirmed") or r.get("blank_overturned"):
        print("  ✗ 不可比却打上了确认/推翻标记")
        ok = False
    else:
        print("  ✓ 不可比时没有打确认/推翻标记")
    if r["evidence"] != "inferred":
        print(f"  ✗ 不可比却把证据等级提成了 {r['evidence']}")
        ok = False
    else:
        print("  ✓ 证据等级保持 inferred（没假装查过空白）")
    if r.get("blank_title"):
        print("  ✗ 不可比却换了标题")
        ok = False
    else:
        print("  ✓ 没有替换标题（结论仍走形状那一套）")
    if not any("不作数" in t for t in r["reasons"]):
        print("  ✗ 没有说明这次比对不作数")
        ok = False
    else:
        print("  ✓ 明确说了这次比对不作数")
    if any("建议查一张空白进样" in t for t in r["reasons"]):
        print("  ✗ 还在说「建议查一张空白」（应该说查同批次的）")
        ok = False
    else:
        print("  ✓ 建议已改写为「同一批次、同一方法」")
    print()
    print("全部通过" if ok else "有失败项")


if __name__ == "__main__":
    main()
