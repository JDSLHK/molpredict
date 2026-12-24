## MolPredict v1.0.1 —— 修复 `.raw` 无法读取

如果你只读 `.mzXML` / `.mzML`，这个版本跟你无关，v1.0.0 继续用就行。

### 修了什么

选任何 `.raw` 都会报这个错：

> 文件读取失败：转换后没找到 C:\Users\\...\Temp\s005_xxx\Blk_01_POS.mzXML

原因是 `msconvert` 的调用参数写错了 —— 输出格式被当成裸参数传进去：

```python
cmd = [msconvert, path, "-o", out_dir, ".mzXML", ...]   # 错的
```

`msconvert` 不认这个位置参数，把它当成另一个输入文件路径忽略掉，于是走了默认的 `--mzML`，实际产出 `Blk_01_POS.mzML`。而代码按 `.mzXML` 去找产物，找不到就报错。

正确的写法是传开关（`msconvert --help` 里写着：`--mzML  write mzML format [default]`）：

```python
cmd = [msconvert, path, "-o", out_dir, "--mzML", ...]   # 对的
```

### 顺手改的两处

- **转换失败时会说清目录里到底有什么。** `msconvert` 有时会「跳过文件但返回 0」，只查返回码看不出来，必须验产物。原来的报错只有一句「没找到」，谁都不知道为什么
- **统一走 mzML。** `.wiff` 只能转 mzML，`.raw` 两种都行，`pyteomics` 都能读 —— 少一条分支就少一处出错的地方

### 自检补上了这一环

**这个 bug 之所以能到你手上，是因为 `--selftest` 从来不碰 `.raw`。** 它查了数据文件、计算链路、界面渲染，唯独跳过了外部程序调用。

现在多了一项 `[3/4] 外部依赖（可选）`，检查两件事：

- 命令里有没有 `--` 开头的输出格式开关（没有就是上面这个 bug）
- 格式开关和找产物用的扩展名对不对得上

```
[3/4] 外部依赖（可选）
  [OK]   msconvert（.raw 转换）　命令构造正确（--mzML），msconvert 已安装：E:\programs\ProteoWizard\msconvert.exe
```

没装 ProteoWizard 也不会报失败，只会提示「未安装（只在读 .raw/.wiff 时需要）」——`.mzXML` / `.mzML` 本来就不需要它。

这项检查我做过去掉修复的验证：把代码改回旧写法，自检会失败并直接指出「命令里没有输出格式开关」。所以它真能拦住这个 bug 复发，不是摆设。

### 升级方式

解压覆盖原来的目录即可。`_internal/data/` 里的化合物库没变，不用重新配置。

如果你之前手动改过 `_internal/data/` 下的文件，覆盖前先备份。

### 已知限制（没变）

- `.raw` / `.wiff` 仍需装 [ProteoWizard](https://www.proteowizard.org/download.html)，软件会自动找 `msconvert.exe`
- 同分异构体区分不了，分子式相同分数就一样
- 不支持金属元素，多电荷需手动指定加合物
