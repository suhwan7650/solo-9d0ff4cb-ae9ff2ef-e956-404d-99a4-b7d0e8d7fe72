#!/usr/bin/env python3
"""C++ 求解器与纯 Python 参考实现的交叉验证。

对 32/64/128 格和多组工况，比较两者的实镀量、补液量、终态余量、
平衡误差、欠镀时刻，要求差异在双精度容差内（两实现同方案，应近一致）。

另对一槽水连续漂洗，在 32/64/128 格对多组槽容/时长/限值工况与
独立 Python 参考实现逐件比对带出量与槽液浓度（同网格同步长）、
校验连续达标件数与逐件物料平衡。8192 格题给值由 test_api.py 直接断言。
"""
from __future__ import annotations

import json
import os
import subprocess
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from ref_solver import solve as py_solve  # noqa: E402
from ref_solver import solve_rinse as py_rinse  # noqa: E402

BIN = os.environ.get(
    "PLATING_SOLVER_BIN",
    os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                 "build", "plating_solver"),
)

CASES = [
    [{"flux": 4, "duration": 0.08}, {"flux": 0, "duration": 0.04},
     {"flux": 4, "duration": 0.08}],
    [{"flux": 4, "duration": 0.2}],
    [{"flux": 0, "duration": 0.08}, {"flux": 0, "duration": 0.04},
     {"flux": 0, "duration": 0.08}],
    [{"flux": 4, "duration": 0.05}, {"flux": 0, "duration": 0.05},
     {"flux": 2, "duration": 0.1}, {"flux": 4, "duration": 0.02}],
    [{"flux": 1, "duration": 0.01}, {"flux": 4, "duration": 0.01}],
]

# 漂洗工况：(tank_volume, rinse_duration, carryout_limit)，配方固定为
# 通量 3.5 / 时长 0.16（覆盖槽容、时长、限值的边界与中间值）。
RINSE_RECIPE = [{"flux": 3.5, "duration": 0.16}]
RINSE_CASES = [
    (3.0, 0.15, 0.4), (0.25, 0.02, 0.0), (0.25, 0.2, 0.4),
    (16.0, 0.2, 1.0), (16.0, 0.02, 0.4), (1.0, 0.1, 0.5),
    (6.0, 0.09, 0.5), (0.75, 0.07, 0.5),
]
TOL = 1e-10
RINSE_TOL = 1e-10
RINSE_BALANCE_TOL = 1e-6
fails = []


def run_cpp(payload: dict) -> dict:
    cp = subprocess.run([BIN], input=json.dumps(payload).encode(),
                        capture_output=True, check=True)
    return json.loads(cp.stdout)


def main() -> int:
    for grid in (32, 64, 128):
        for ci, segs in enumerate(CASES):
            payload = {"grid": grid, "segments": segs}
            cp = subprocess.run([BIN], input=json.dumps(payload).encode(),
                                capture_output=True, check=True)
            cpp = json.loads(cp.stdout)
            py = py_solve(grid, segs)
            for key in ("total_deposition", "total_replenishment",
                        "final_residual", "min_concentration"):
                d = abs(cpp[key] - py[key])
                ok = d <= TOL
                if not ok:
                    fails.append(f"g{grid} case{ci} {key} d={d:.3e}")
            # 欠镀时刻
            for si, (cs, ps) in enumerate(
                    zip(cpp["segments"], py["segments"])):
                civ = cs["underplating_intervals"]
                piv = ps["underplating_intervals"]
                if len(civ) != len(piv):
                    fails.append(f"g{grid} case{ci} seg{si} 欠镀区间数不符")
                    continue
                for k, (cc, pc) in enumerate(zip(civ, piv)):
                    for x, y in zip(cc, pc):
                        if abs(x - y) > TOL:
                            fails.append(
                                f"g{grid} case{ci} seg{si} iv{k} d={abs(x-y):.3e}")
            assert cpp["mass_balance_error"] <= 1e-9

    # 一槽水连续漂洗：32/64/128 格 C++ vs Python 参考（同网格同 dt）。
    for grid in (32, 64, 128):
        for ci, (vol, dur, lim) in enumerate(RINSE_CASES):
            payload = {"grid": grid, "segments": RINSE_RECIPE,
                       "tank_volume": vol, "rinse_duration": dur,
                       "pieces": 64, "carryout_limit": lim}
            cpp = run_cpp(payload)
            py = py_rinse(grid, RINSE_RECIPE, vol, dur, 64, lim)
            tag = f"rinse g{grid} case{ci}"
            if cpp["consecutive_within_limit"] != py["consecutive_within_limit"]:
                fails.append(
                    f"{tag} 连洗件数 C++={cpp['consecutive_within_limit']} "
                    f"Py={py['consecutive_within_limit']}")
            d = abs(cpp["final_tank_concentration"]
                    - py["final_tank_concentration"])
            if d > RINSE_TOL:
                fails.append(f"{tag} 终槽液浓度 d={d:.3e}")
            for cp_piece, py_piece in zip(cpp["pieces"], py["pieces"]):
                for key in ("carryout", "tank_concentration"):
                    d = abs(cp_piece[key] - py_piece[key])
                    if d > RINSE_TOL:
                        fails.append(
                            f"{tag} piece{cp_piece['index']} {key} d={d:.3e}")
            if cpp["max_mass_balance_error"] > RINSE_BALANCE_TOL:
                fails.append(
                    f"{tag} 平衡误差 {cpp['max_mass_balance_error']:.3e}")

    if fails:
        print("交叉验证失败：")
        for f in fails:
            print(" -", f)
        return 1
    print(f"全部 {len(CASES)*3} 组电镀工况、"
          f"{len(RINSE_CASES)*3} 组漂洗工况 C++/Python 交叉验证通过"
          f"（容差 {TOL}）")
    return 0


if __name__ == "__main__":
    sys.exit(main())
