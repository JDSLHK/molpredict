# -*- coding: utf-8 -*-
"""端到端：m/z + 文件 → 完整结论（含 MS2）。

用法：
    python demo.py                       # 用 testdata/QC-1_POS.mzXML
    python demo.py 你的文件.mzXML        # 用指定文件
    python demo.py 你的文件.mzXML POS 2>  # 后两个参数可省

⚠️ 路径原本写死成开发的机器上的绝对路径，别人 clone 下来必然报文件不存在。
   改成相对脚本自身的位置，并在文件不在时给一句人话，而不是 traceback。

    testdata/ 不在仓库里（原始质谱数据体积大、含实验数据，见 .gitignore），
    得自己放一份。用 `python demo.py <文件>` 指过去更省事。
"""
import io
import os
import sys

sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding="utf-8")

import solve

HERE = os.path.dirname(os.path.abspath(__file__))
DEFAULT = os.path.join(HERE, "testdata", "QC-1_POS.mzXML")

# 317.0564 = 腺苷（有 MS2，能验碎片匹配）
# 139.1232 / 361.0204 / 150.1280 = 不同质量段，看候选数和评分变化
CASES = [317.0564, 139.1232, 361.0204, 150.1280]


def main(argv):
    path = argv[1] if len(argv) > 1 else DEFAULT
    polarity = argv[2] if len(argv) > 2 else "POS"

    if not os.path.exists(path):
        print(f"找不到质谱文件：{path}")
        print()
        print("testdata/ 不在仓库里（原始数据不进版本库）。要么把自己的")
        print("mzXML/mzML 放进 testdata/，要么直接指路径：")
        print(f"    python demo.py D:\\你的数据\\sample.mzXML")
        return 1

    print(f"文件：{path}")
    print(f"极性：{polarity}")
    print()
    for mz in CASES:
        r = solve.solve_from_file(mz, path, polarity)
        print(solve.format_result(r))
        print()
        print()
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
