## v1.0.5 — 2026-12-24

把转换时那个全黑的控制台窗口去掉了。

> **2026-12-25 补记**：v1.1.0 ~ v1.1.3 期间加过一套污染诊断功能，后来决定
> 从本软件剥离（理由见 `CHANGELOG.md` 顶部和 `docs/PROJECT_HISTORY.md` 第五章），
> 代码留在 `archive/peak-quality/`。本版是剥离后的重新发布 ——
> 功能等同 v1.0.2 加上下面这个黑框修复，不含任何背景/污染判断。

### 修复：转换 `.raw` 时弹出一个全黑的窗口

现象：点「开始转换」，屏幕上多出一个标题为 `E:\programs\ProteoWizard\msconvert.exe` 的窗口，里面**一个字都没有**，还能最小化、关闭。

原因是 `msconvert.exe` 属于**控制台子系统程序**，而 `MolPredict.exe` 是 GUI 子系统进程、本身没有控制台。Windows 启动子进程时发现这个子进程需要控制台，就新造一个给它 —— 所以有窗口。

窗口为什么是全黑的：我们本来就把 msconvert 的 stdout/stderr 接到了管道上（不然拿不到 `writing spectra: 1270/9254` 这种进度），控制台收不到任何字节，所以空着。一个纯黑窗口比有输出的窗口更容易让人以为程序坏了。

修法是启动时带 `CREATE_NO_WINDOW` 标志，让 Windows **根本不创建**这个窗口。

没有用 `STARTUPINFO` + `SW_HIDE` 的原因：那个只是"创建完立刻藏起来"，窗口仍会被创建、仍会在任务栏闪一下，而且子进程能自己再 `ShowWindow` 显出来。`CREATE_NO_WINDOW` 是微软给 GUI 程序调命令行工具时推荐的做法，更彻底。

### 验证

对照实验（`pythonw.exe` 当无控制台父进程，跑真实的 `Blk_01_POS.raw`，转换期间枚举系统可见窗口）：

| 情况 | 转换期间出现的窗口 | 耗时 |
|---|---|---|
| 不加 flag | `E:\programs\ProteoWizard\msconvert.exe` | 9.1 秒 |
| 加 `CREATE_NO_WINDOW` | 无 | 8.6 秒 |

不加 flag 时探到的窗口标题，和你截图里的一模一样。

为什么必须在 `pythonw.exe` 里测：bash 终端自己有控制台，Python 子进程直接复用它，根本不会新建窗口 —— 在那种环境里测什么都显示「不弹窗」，测不出真问题。只有同样没有控制台的父进程，才等价于 `MolPredict.exe` 的环境。

另外加了 5 项静态检查（常量存在、值正确、`Popen` 确实传了 `creationflags=`、用的就是 `_CREATE_NO_WINDOW`），防止以后改代码时把这个 flag 弄丢 —— 丢了不会报错，只会在用户屏幕上多一个黑框，测试是抓不到的。
