## MolPredict v1.0.2 —— scan 号跟 Xcalibur 对齐

修一个对不上仪器的问题：软件里显示的 scan 号比 Xcalibur 小 1。

### 问题

比如在 Xcalibur 里看 RT 7.97 的那张二级谱是 **scan 7724**，MolPredict 里显示 **7723**。查谱、跟同事核对、写实验记录都别扭。

### 原因

pyteomics 读 mzML 给的 `index` 是**从 0 开始的数组下标**，而仪器的扫描号从 **1** 开始。

实测这一份数据：

```
index = 7723
id    = controllerType=0 controllerNumber=1 scan=7724
```

Xcalibur 显示的是 `id` 里那个 7724，我们读的是 `index` 那个 7723。差 1。

### 改法

从 `id` 里解析 `scan=N`。这个字段是 ProteoWizard 转换时从采集软件抄过来的，所以它才是仪器自己的编号，也才是你在 Xcalibur / MassHunter 里看到的那个数。

**没有简单粗暴地 `index + 1`**，因为：

- 有些数据在转换时合并或跳过了部分谱，`index` 和 `scan` 的偏移不是常数
- Thermo 的 nativeID 写法是 `spectrum=1234`，不是 `scan=`

两种写法都处理，实在解析不出来才退回 `index+1`，保证不会再差 1。

### 验证

同一份 `Blk_01_POS.raw`，m/z 102.1281：

| | 修复前 | 修复后 | Xcalibur |
|---|---|---|---|
| 同位素谱（MS1, RT 7.968） | 7722 | **7723** | 7723 |
| 二级谱（MS2, RT 7.970） | 7723 | **7724** | 7724 |

另外确认了 `.raw` 和 `.mzXML` 两条路径给出的 scan 号完全一致 —— 这点很重要，否则同一个文件换个格式打开就对不上了。

### 升级方式

解压覆盖原目录。化合物库没变，不用重新配置。

### 已知限制（没变）

- `.raw` / `.wiff` 需要装 [ProteoWizard](https://www.proteowizard.org/download.html)
- 同分异构体区分不了
- 不支持金属元素，多电荷需手动指定加合物
