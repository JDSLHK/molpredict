# 峰质量判断 / 污染背景识别 —— 归档

这份代码原本是 MolPredict 的一个功能模块（v1.1.0 ~ v1.1.3），
2026-12-25 从 MolPredict 里剥离出来，准备做成独立的软件。

剥离的理由和这一路的完整记录见 `../../docs/PROJECT_HISTORY.md`。
这份文件只讲代码本身怎么用。

---

## 这个模块回答什么

> 这个 m/z 上的信号，能不能拿去做后续分析？

不是「这个 m/z 是什么」（那是 MolPredict 的事），
而是「这个峰本身靠不靠得住」。

判断依据分两类，证据等级差得很远：

| 依据 | 等级 | 说明 |
|---|---|---|
| 空白实测比对 | **测出来的** | 同一份空白里这个 m/z 有没有信号，是真的测了 |
| 全 RT 响应（full_rt） | 形状推断 | 首尾都有可观响应 → 信号不依赖色谱保留 |
| 干扰物库命中 | 知识匹配 | m/z 对得上已知污染物，只是「可能是」 |
| 峰形形态指标 | 形状推断 | 中位比、峰宽、检出率等 |

🚨 **这个区分是整个模块最重要的东西**，比任何阈值都重要。
把形状推断和实测比对混在一起说，用户就分不清哪句能信。

---

## 文件说明

```
code/
  pollution.py          核心判定引擎（2244 行，全部逻辑在这里）
  contaminant.py        干扰物库查询（Keller 库 + 手工补充）
  contaminant_tab.py    界面层：独立的「干扰物」标签页
  build_contaminants.py 从原始数据构建 contaminants.json.gz

data/
  contaminants.json.gz  干扰物库（20.8 KB 压缩 / 0.23 MB 解压）
                          contaminants 808 条 + repeating_units 40
                          + adducts 78 + solvents 38

tests/
  test_contaminant.py   154 项测试

docs/
  RELEASE_NOTES_v1.1.0.md ~ v1.1.3.md   四个版本的发布说明（原始措辞）

builds/
  MolPredict-v1.1.0~1.1.3-win64.zip     四个版本的打包成品，可直接跑起来看

verify/
  _verify_*.py          真实数据验证脚本（见下）
  _probe_*.py           单点拆解工具
  _shot_*.py            离屏渲染截图脚本
  screenshots/          当时渲染出来的卡片截图（27 张）
    _shot_blank_*.png     空白比对三种状态（confirm / incomparable / overturn）
    _shot_real_*.png      真实数据卡片（level 分支、under_peak 两种）
    _zoom_card*.png       大字号放大，看文案有没有悬空转折
    _shots/               四档 verdict 配色 + e2e 截图
  spectra_extract_eic.py  从主项目 spectra.py 抽出的 EIC 提取函数
```

⚠️ `builds/` 不进 git（167 MB，在 .gitignore 里），但本地保留着 ——
想跑旧版本看效果直接解压即可，不用重新构建。
`data/contaminants.json.gz` 只有 21 KB，进库了，clone 下来就能用。

⚠️ `verify/` 里的脚本是**当时**的状态，其中三个会 import 主项目里
已被删掉的东西（`_probe_html.py` / `_verify_bold.py` 调
`app._render_pollution`，`_probe_tol.py` 调 `spectra.extract_eic`），
拿到这里只为留证据，不能直接跑。要复现得先把
`code/` 里的模块放回主项目、把 `spectra_extract_eic.py` 贴回
`spectra.py` 尾部。这也是为什么它们该跟着代码走、而不是留在主项目根目录。

---

## 核心 API

```python
import pollution as P
import spectra

eic = spectra.extract_eic(path, mz, tol_da=0.0007)   # 抽 EIC
res = P.judge(eic, hits=[])                          # 单份数据判形态
# res["verdict"]     pollute / suspect / early / pass
# res["full_rt"]     bool，是否全 RT 有响应
# res["shape"]       形态指标 dict
# res["reasons"]     给人看的理由（中文，完整句子）
# res["evidence"]    "measured" / "inferred"

# 有空白时
cmp = P.compare_blank(eic_sample, eic_blank, res_sample, res_blank)
# cmp["state"]  confirm / overturn / under_peak / irrelevant / no_info / incomparable
P._apply_blank_verdict(res_sample, cmp)              # 按空白结论改写 verdict
sentences, title = P.blank_sentences(cmp, mz)        # 生成文案
```

`P._selftest()` 会在打包版启动时跑，覆盖六种比对状态 + confirm 的两条路。

---

## 六种比对状态（v1.1.3 的最终形态）

| 状态 | 含义 | 判据 |
|---|---|---|
| `confirm` | 空白里也有这个信号 | 见下方两条路 |
| `under_peak` | 背景 + 真峰叠在同一个 m/z | 空白贯穿，样品是集中真峰且峰值 > 空白 3 倍 |
| `overturn` | 空白里没有，不是系统背景 | 样品贯穿、空白不贯穿 |
| `irrelevant` | 样品信号明显超过背景 | 样品峰值 > 空白 3 倍且形态不像单峰 |
| `no_info` | 两边都不贯穿，空白帮不上忙 | — |
| `incomparable` | 两份数据色谱条件不同，比对作废 | 梯度长度差 > 10% 或扫描速率差 > 25% |

### confirm 有两条路

```
① via="shape"   两边形状都贯穿（full_rt 都为真）
② via="level"   只有空白贯穿，但样品峰值 <= 空白 3 倍
```

第二条路是 2026-12-25 用同批真实数据补的。起因是 6 个 m/z 全被判成
`irrelevant`，而它们的字符画是这样的：

```
m/z 87.0555  样品 [▆▆▄▃▃▃▂▂▂▁▁▁▂▁▁▅▅▁▁▁▄▂▁▁▁▁▁▁▁▁▁▁▁ ▁▁▁▄▅▅▇▇███▇]
             空白 [▅▅█▄▃▃▂▂▁▁▁▁▁▁▁▁▁▁▁▁▁▁▁▁▁▁▁▁▁▁▁▁ ▁▁▃▅▅▆▇███▇]
```

两条曲线几乎重合。样品峰值 2.0e6 = 空白峰值 2.0e6 ——
背景就是样品里看到的全部信号，判「背景没波及」是明确的错。

它们没走 `full_rt` 是因为 `detect_rate` 只有 70~85%：
中段强度掉到检测阈以下，扫描就「测不到」。但中段低不等于没信号，
基质抑制把背景压低是样品侧的常态。

---

## 关键阈值及其来处

⚠️ **全部是实测标定的，换仪器必须重标。** 代码里没有自动标定。

| 常量 | 值 | 依据 |
|---|---|---|
| `_FULL_RT_DETECT` | 0.90 | 泰哥给的判据 |
| `_FULL_RT_EDGE` | 5.0e5 | 泰哥给的 Thermo Q Exactive 噪底基准 |
| `_FULL_RT_DETECT_STRICT` | 0.95 | 补低浓度侧盲区，实测 118.0865 样品 89% / 空白 100% 正好分开 |
| `_FULL_RT_EDGE_FRAC` | 0.10 | 同上，两端至少是峰值的 10% |
| `_SAME_AS_BLANK_RATIO` | 3.0 | 实测分界：6 个可疑项 0.09~1.74，3 个 under_peak 11.0~295，中间空 6 倍 |
| `med_ratio < 0.15` | 0.15 | 实测背景污染 40%/57.6%，死体积峰 3.5%/4.0%，隔一个数量级 |
| `edge_frac < 0.10` | 0.10 | 真峰两端落回基线 |
| `w50_frac < 0.15` | 0.15 | 峰宽不超过梯度 15% |

`5e5` 这个绝对门槛的教训值得记住：它是给**样品**定的噪底基准，
拿它卡空白就等于要求背景跟样品一样强，这不成立。
空白背景的 `edge_level` 常落在 1e5~1e6，所以必须有相对判据兜底。

---

## 验证脚本怎么用

真实数据在 `testdata/same/{Blk_01_POS, SR_1_POS}.raw`（同批采集，POS）。
先转成 mzML，然后：

```bash
# 路径写在脚本顶部的 BLANK / SAMPLE 常量里
python _verify_bg.py      # 从空白出发找贯穿型 m/z，逐项核对（16 个）
python _verify_bg2.py     # 扩大取样（64 个）+ 阈值敏感度分析
python _probe_via.py      # 看 confirm_via 分布和成稿文案
python _shot_real.py      # 离屏渲染真实数据的卡片（需要 PySide6）
```

`_verify_bg2.py` 是最有用的那个：它会打出「样/空 落在阈值附近的 m/z」，
一眼看出阈值取得稳不稳。最终结果：

```
扫 64 个 m/z → confirm 36（shape 10 / level 26）/ under_peak 16
                / irrelevant 3 / no_info 9，反常组合 0
```

---

## 已知局限（做新软件时要正视）

1. **`_SAME_AS_BLANK_RATIO = 3.0` 这条分界需要领域判断确认。**
   实测 `irrelevant` 里剩 3 个：样/空 3.53 / 3.81 / 4.49。
   3~4 倍的信号到底算「背景没盖住它」还是「背景还在里面」，
   这个得懂 LC-MS 的人定，不是调参能解决的。

2. **`no_info` 占了相当大的比例。** 64 个里 9 个。它们是两边都有峰
   但都不贯穿的弱背景（`edge_level` 只有 5e4 量级）。判 no_info 是诚实的，
   但覆盖不到。

3. **文案生成和判定逻辑耦合太紧。** `blank_sentences()` 里写死了
   「样品侧被基质抑制」这类解释，一旦判据变了文案就跟着错。
   做新软件时建议拆开：先出结构化事实，再由界面层组织语言。

4. **原本是「给判定」，定位改成「给事实」后大量代码可以删。**
   六种状态、`confirm_via`、阈值调参这些复杂度，全部是为了
   「输出一个结论」才长出来的。如果只摊开 EIC 字符画 + 几个数字，
   用户三秒就能自己判断，也不需要担心措辞自相矛盾。
   **这是剥离时最重要的认识。**
