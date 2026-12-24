# -*- coding: utf-8 -*-
"""端到端：m/z + 文件 → 完整结论（含 MS2）。"""
import sys, io
sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding='utf-8')
import solve

PATH = r"E:/GitHub/S-005-formula-finder/testdata/QC-1_POS.mzXML"

CASES = [317.0564, 139.1232, 361.0204, 150.1280]

for mz in CASES:
    r = solve.solve_from_file(mz, PATH, "POS")
    print(solve.format_result(r))
    print()
    print()
