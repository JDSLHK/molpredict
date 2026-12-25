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
"""
import os
import sys
import zipfile

SRC = "dist_v116/MolPredict"
OUT = "MolPredict-v1.1.3-win64.zip"
ROOT = "MolPredict"        # zip 里的顶层目录名


def main():
    if not os.path.isdir(SRC):
        print(f"构建目录不存在：{SRC}")
        return 1

    n = 0
    with zipfile.ZipFile(OUT, "w", zipfile.ZIP_DEFLATED,
                         compresslevel=6) as zf:
        for dirpath, _dirnames, filenames in os.walk(SRC):
            for fn in filenames:
                full = os.path.join(dirpath, fn)
                # arcname 里必须用正斜杠
                rel = os.path.relpath(full, SRC).replace(os.sep, "/")
                zf.write(full, f"{ROOT}/{rel}")
                n += 1

    size = os.path.getsize(OUT)
    print(f"打包完成：{OUT}")
    print(f"  文件数 {n}")
    print(f"  大小   {size / 1024 / 1024:.1f} MB")
    return 0


if __name__ == "__main__":
    sys.exit(main())
