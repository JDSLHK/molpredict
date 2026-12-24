# -*- mode: python ; coding: utf-8 -*-
"""PyInstaller 打包配置 —— MolPredict 分子式预测

为什么用**目录模式**（--onedir）而不是单文件（--onefile）
=====================================================
① 数据有 2 MB（compounds.json.gz + 三个中文名 json）。单文件模式
   每次启动都要把这 2 MB 解压到临时目录，冷启动慢 1~2 秒；
   目录模式直接从磁盘读，没有这个开销。
② 用户要能换数据。目录模式把 data/ 放在 exe 旁边，换个化合物库
   直接覆盖文件就行，不用重新打包。单文件模式做不到 ——
   数据藏在 exe 里，compound_name._data_dir() 也优先找同级目录，
   但单文件模式下用户根本看不到「同级」在哪。
③ 杀毒软件对单文件 exe 更敏感（自解压行为像加壳）。

排除掉的东西
===========
· data/_chebi、data/_lipidmaps  —— 共 45 MB，只在 build_*.py 下载
  原始数据时用，运行时完全不读。打进去纯属浪费体积。
· matplotlib 的样例数据、tkinter 等 —— 见 excludes。
"""

import os
import sys

HERE = os.path.abspath(os.getcwd())

# 运行时真正需要的文件（都是小文件）
datas = [
    ("data/compounds.json.gz",   "data"),
    # 🚨 干扰物库必须打进去（2026-12-24）
    # 21 KB，但漏了它「干扰查询」页和污染诊断的库匹配就全空 ——
    # 而且不会报错，只是查不到东西，用户以为库里没这个离子。
    ("data/contaminants.json.gz", "data"),
    ("data/zh_labels.json",      "data"),
    ("data/zh_manual.json",      "data"),
    ("data/zh_fallback.json",    "data"),
    ("data/zh_labels.meta.json", "data"),
    ("assets/molpredict.png",    "assets"),
]

# 隐蔽导入：PySide6 的插件常靠运行时动态加载，静态分析看不到
hiddenimports = [
    "pyteomics.mzxml",
    "pyteomics.mzml",
    "pyteomics.auxiliary",
    "PySide6.QtCore",
    "PySide6.QtGui",
    "PySide6.QtWidgets",
]

# 明确不要的东西，减小体积
# ======================================================
# ⚠️ 这份清单是**实测导出来的**，不是想当然（2026-12-24）
# ------------------------------------------------------------------
# 第一版没写全，打出来 539 MB。用 du 逐个看，发现环境里装的
# pyarrow / PyQt5 / PyQt6 / scipy / pandas 全被拽进去了 ——
# 但这个项目一个都不用：
#   · 界面是 PySide6 自绘，没有 matplotlib（app.py 注释里写着
#     「引 matplotlib 要几十 MB 和几秒启动，就为几根柱子 —— 不值」）
#   · 没有 scipy / pandas / pyarrow 的 import
#   · PyQt5/6 是 PySide6 的邻居包，PyInstaller 的 hook 会一起扫
#
# 教训：PyInstaller 不会只打你用到的，它会把环境里**名字相近、
# 被 hook 提到**的都收集进来。必须显式 excludes，否则用户下载一个
# 500 MB 的包，里面 400 MB 是垃圾。
excludes = [
    "tkinter", "unittest", "pydoc", "doctest", "test",
    # 完全没用到的重型库
    "scipy", "pandas", "pyarrow", "matplotlib",
    "mpl_toolkits", "IPython", "jupyter", "notebook",
    "sqlalchemy", "cv2", "sklearn", "numba", "llvmlite",
    # 另一个 Qt 绑定（本项目用 PySide6）
    "PyQt5", "PyQt6", "sip", "PySide2",
    # PySide6 里用不到的子模块
    "PySide6.QtNetwork", "PySide6.QtQml", "PySide6.QtQuick",
    "PySide6.QtQuickWidgets", "PySide6.QtWebEngineCore",
    "PySide6.QtWebEngineWidgets", "PySide6.QtWebChannel",
    "PySide6.Qt3DCore", "PySide6.Qt3DRender", "PySide6.Qt3DAnimation",
    "PySide6.QtMultimedia", "PySide6.QtMultimediaWidgets",
    "PySide6.QtCharts", "PySide6.QtDataVisualization",
    "PySide6.QtBluetooth", "PySide6.QtNfc", "PySide6.QtPositioning",
    "PySide6.QtSql", "PySide6.QtTest", "PySide6.QtDesigner",
    "PySide6.QtHelp", "PySide6.QtOpenGL", "PySide6.QtOpenGLWidgets",
    "PySide6.QtPdf", "PySide6.QtPdfWidgets", "PySide6.QtPrintSupport",
    "PySide6.QtSerialPort", "PySide6.QtStateMachine",
    "PySide6.QtSvg", "PySide6.QtSvgWidgets",
    "PySide6.QtTextToSpeech", "PySide6.QtUiTools",
    "PySide6.QtXml", "PySide6.QtConcurrent",
    # PIL 只用了一点点，ImageQt 依赖 Qt 绑定会拖进 PyQt
    "PIL.ImageQt", "PIL.ImageTk",
]

a = Analysis(
    ["app.py"],
    pathex=[HERE],
    binaries=[],
    datas=datas,
    hiddenimports=hiddenimports,
    hookspath=[],
    hooksconfig={},
    runtime_hooks=[],
    excludes=excludes,
    noarchive=False,
    optimize=0,
)

pyz = PYZ(a.pure)

# ⚠️ excludes 管不到 Qt 的 DLL（2026-12-24 实测）
# ==================================================
# PySide6 的 hook 会把整套 DLL 和插件塞进来，excludes 里写
# "PySide6.QtPdf" 只挡 Python 层导入，**挡不住 Qt6Pdf.dll 被拷进来**。
# 第一版排完 excludes 还有 91 MB PySide6，就是用 du 看出来的：
#
#   opengl32sw.dll  20 MB  软件 OpenGL 渲染器，只在没显卡驱动的机器上兜底
#   Qt6Quick.dll     6 MB  QML 运行时
#   Qt6Qml.dll       5 MB  同上
#   Qt6Pdf.dll       4 MB  本软件不生成 PDF
#   Qt6Network.dll   2 MB  纯本地计算，不联网
#
# 这个软件只用 QtCore / QtGui / QtWidgets 三件套，其余全是负担。
# 必须在 Analysis 之后、EXE 之前过滤 a.binaries。
_DROP = (
    "opengl32sw", "qt6quick", "qt6qml", "qt6pdf", "qt6network",
    "qt6opengl", "qt6svg", "qt6dbus", "qt6printsupport",
    "qt6virtualkeyboard", "qt6designer", "qt6test",
    "qml", "qmlmodels", "qmlworkerscript",
)
_BIN_KEEP = []
for _dest, _src, _kind in a.binaries:
    _low = _dest.lower().replace("\\", "/")
    if any(k in _low for k in _DROP):
        continue
    _BIN_KEEP.append((_dest, _src, _kind))
a.binaries = _BIN_KEEP

# 翻译文件也砍掉，只留中英文（Qt 自带几十种语言，每个几十 KB）
_DATAS_KEEP = []
for _dest, _src, _kind in a.datas:
    _low = _dest.lower().replace("\\", "/")
    if "translations/" in _low:
        # 保留 zh_CN / zh_TW / en，其余丢
        if not any(x in _low for x in ("zh_cn", "zh_tw", "en.qm", "_en.")):
            continue
    _DATAS_KEEP.append((_dest, _src, _kind))
a.datas = _DATAS_KEEP

exe = EXE(
    pyz,
    a.scripts,
    [],
    exclude_binaries=True,
    name="MolPredict",
    debug=False,
    bootloader_ignore_signals=False,
    strip=False,
    upx=False,              # UPX 压缩过的 exe 更容易被误判为病毒
    console=False,          # 双击不弹黑窗
    disable_windowed_traceback=False,
    argv_emulation=False,
    target_arch=None,
    codesign_identity=None,
    entitlements_file=None,
    icon="assets/molpredict.ico",
)

coll = COLLECT(
    exe,
    a.binaries,
    a.datas,
    strip=False,
    upx=False,
    upx_exclude=[],
    name="MolPredict",
)
