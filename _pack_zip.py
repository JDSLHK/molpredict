"""打发布包：用 zipfile 而不是 Compress-Archive。

⚠️ 为什么不用 PowerShell 的 Compress-Archive（2026-12-25 踩到）
----------------------------------------------------------
它写进 zip 的路径分隔符是**反斜杠**：
    MolPredict\\MolPredict.exe
而 ZIP 规范要求正斜杠，v1.1.2 及以前的包也都是正斜杠：
    MolPredict/MolPredict.exe

后果：Windows 资源管理器能解压（它容忍），但 unzip / 7-Zip 命令行 /
macOS / Linux 上解压会告警甚至生成一个名字里带反斜杠的畸形文件。
一个 exe 发布包不该带这种坑。

zipfile 默认写正斜杠，且能精确控制压缩级别和根目录层级。

用法
====
    python _pack_zip.py            # 版本号取 VERSION 常量
    python _pack_zip.py 1.0.6      # 命令行指定，不改成文件

产物是 MolPredict-v<版本>-win64.zip，放在当前目录。
zip 内顶层目录固定叫 MolPredict/ —— 用户解压出来就是一个文件夹，
不会把一堆文件撒在桌面。

⚠️ 版本号要在这里改一次、在 README 里改一次，两处必须一致
   （README 有两处引用：顶部那一行 + 安装章节）。改漏了下载链接
   会指向不存在的文件。
"""
import os
import sys
import zipfile

VERSION = "1.0.5"          # 发新版时改这里，或命令行传参

SRC = "dist/MolPredict"
ROOT = "MolPredict"        # zip 里的顶层目录名


def main(argv):
    ver = argv[1].lstrip("v") if len(argv) > 1 else VERSION
    out = f"MolPredict-v{ver}-win64.zip"

    if not os.path.isdir(SRC):
        print(f"构建目录不存在：{SRC}")
        print("先跑 pyinstaller MolPredict.spec --noconfirm")
        return 1

    n = 0
    with zipfile.ZipFile(out, "w", zipfile.ZIP_DEFLATED,
                         compresslevel=6) as zf:
        for dirpath, _dirnames, filenames in os.walk(SRC):
            for fn in filenames:
                full = os.path.join(dirpath, fn)
                # arcname 里必须用正斜杠
                rel = os.path.relpath(full, SRC).replace(os.sep, "/")
                zf.write(full, f"{ROOT}/{rel}")
                n += 1

    size = os.path.getsize(out)
    print(f"打包完成：{out}")
    print(f"  文件数 {n}")
    # 用十进制 MB（÷1e6），和 GitHub Releases 页面上显示的数字一致。
    # 早先写 /1024/1024 得 42.5，而网页上是 44.6 —— 同一份文件两个数，
    # 对照 README 时容易以为打错了包。
    print(f"  大小   {size / 1e6:.1f} MB")

    # 顺手验一遍：路径分隔符和污染残留
    with zipfile.ZipFile(out) as zf:
        names = zf.namelist()
        bad_sep = [x for x in names if "\\" in x]
        leftovers = [x for x in names if "contaminant" in x.lower()]
        broken = zf.testzip()
    if bad_sep:
        print(f"  ⚠️ {len(bad_sep)} 个条目用了反斜杠")
    if leftovers:
        print(f"  ⚠️ 包里有已剥离功能的文件：{leftovers}")
    if broken:
        print(f"  ⚠️ zip 损坏：{broken}")
    if not (bad_sep or leftovers or broken):
        print("  校验：路径分隔符正常，无残留文件")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
