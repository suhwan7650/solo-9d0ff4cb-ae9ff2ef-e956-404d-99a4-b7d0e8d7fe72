#!/usr/bin/env python3
"""端到端与一致性测试（通过 HTTP 调用运行中的 FastAPI 服务）。

覆盖：
  1. 题面样例（通量 4/0/4，段长 0.08/0.04/0.08）在 32/64/128 格上的
    首欠镀时刻误差（容差 0.004/0.002/0.001）、物料平衡（≤1e-6）、非负性；
  2. 同服务交替跑样例与全零通量版本，各三次，读数逐字节一致；
  3. 全零通量：实镀量 0、终态余量 1、平衡误差 ~0；
  4. 参数校验（段数、通量/时长越界、非法网格）返回 422；
  5. 8192 格样例单独可跑（默认跳过，加 --slow 启用）；
  6. 一槽水连续漂洗：题给工况（通量 3.5、槽容 3、漂洗 0.15、限值 0.4）
     连洗 3 件，首件/第 4 件带出量与 64 件后槽液浓度误差 ≤2e-4，
     逐件累计收支绝对差 ≤1e-6；参数校验与重复调用一致性；
     64 件与 1 件耗时比 ≤6（直接调用发布版二进制，取 3 次最小值）。

用法：python -I tests/test_api.py [--base http://127.0.0.1:8000]
"""
from __future__ import annotations

import argparse
import json
import os
import subprocess
import sys
import time
import urllib.error
import urllib.request

REF_FIRST_UNDER = 0.0490874
TOL = {32: 0.004, 64: 0.002, 128: 0.001}
BALANCE_TOL = 1e-6

# 一槽水连续漂洗题给工况与发布值。
RINSE_CASE = {
    "segments": [{"flux": 3.5, "duration": 0.16}],
    "tank_volume": 3,
    "rinse_duration": 0.15,
    "pieces": 64,
    "carryout_limit": 0.4,
}
RINSE_EXPECT_COUNT = 3
RINSE_EXPECT_FIRST = 0.30652
RINSE_EXPECT_FOURTH = 0.40882
RINSE_EXPECT_FINAL_TANK = 0.76281
RINSE_TOL = 2e-4
RINSE_BALANCE_TOL = 1e-6
RINSE_SPEEDUP_LIMIT = 6.0

SAMPLE = {
    "grid": 128,
    "segments": [
        {"flux": 4, "duration": 0.08},
        {"flux": 0, "duration": 0.04},
        {"flux": 4, "duration": 0.08},
    ],
}
ZERO_FLUX = {
    "grid": 128,
    "segments": [
        {"flux": 0, "duration": 0.08},
        {"flux": 0, "duration": 0.04},
        {"flux": 0, "duration": 0.08},
    ],
}


def post(base: str, payload: dict, expect: int = 200, path: str = "/calculate") -> dict:
    req = urllib.request.Request(
        base.rstrip("/") + path,
        data=json.dumps(payload).encode(),
        headers={"Content-Type": "application/json"},
        method="POST",
    )
    try:
        with urllib.request.urlopen(req, timeout=900) as resp:
            body = resp.read().decode()
            code = resp.status
    except urllib.error.HTTPError as e:
        body = e.read().decode()
        code = e.code
    if code != expect:
        raise AssertionError(f"HTTP {code}（期望 {expect}）：{body}")
    return json.loads(body)


def approx(a: float, b: float, tol: float) -> bool:
    return abs(a - b) <= tol


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--base", default="http://127.0.0.1:8000")
    args = ap.parse_args()
    failures: list[str] = []

    def check(name: str, cond: bool, detail: str = "") -> None:
        print(f"[{'PASS' if cond else 'FAIL'}] {name} {detail}")
        if not cond:
            failures.append(name)

    # 1. 三档网格精度与平衡
    for grid, tol in TOL.items():
        payload = json.loads(json.dumps(SAMPLE))
        payload["grid"] = grid
        r = post(args.base, payload)
        first_under = r["segments"][0]["underplating_intervals"][0][0]
        err = abs(first_under - REF_FIRST_UNDER)
        check(
            f"{grid}格 首欠镀时刻误差≤{tol}",
            err <= tol,
            f"(t={first_under:.7f}, err={err:.6f})",
        )
        check(
            f"{grid}格 物料平衡≤1e-6",
            r["mass_balance_error"] <= BALANCE_TOL,
            f"(err={r['mass_balance_error']:.2e})",
        )
        check(f"{grid}格 浓度非负", r["min_concentration"] >= 0.0,
              f"(min={r['min_concentration']:.3e})")
        # 复镀段先达设定再欠镀：段2存在欠镀区间且起点晚于段2起点
        seg2 = r["segments"][2]
        check(
            f"{grid}格 复镀段先达设定再欠镀",
            len(seg2["underplating_intervals"]) == 1
            and seg2["underplating_intervals"][0][0] > 0.12,
            f"(iv={seg2['underplating_intervals']})",
        )
        # 实镀量不超过设定通量*时长
        for s in r["segments"]:
            cap = s["flux_set"] * s["duration"]
            check(
                f"{grid}格 段{s['index']}实镀≤设定",
                s["actual_deposition"] <= cap + 1e-12,
                f"(dep={s['actual_deposition']:.6f}, cap={cap:.6f})",
            )

    # 2+3. 交替一致性（样例/全零各三次，共六次交替）
    sample_runs: list[dict] = []
    zero_runs: list[dict] = []
    for i in range(3):
        sample_runs.append(post(args.base, SAMPLE))
        zero_runs.append(post(args.base, ZERO_FLUX))
    canonical_s = json.dumps(sample_runs[0], sort_keys=True)
    canonical_z = json.dumps(zero_runs[0], sort_keys=True)
    check(
        "样例三次读数一致",
        all(json.dumps(x, sort_keys=True) == canonical_s for x in sample_runs),
    )
    check(
        "全零三次读数一致",
        all(json.dumps(x, sort_keys=True) == canonical_z for x in zero_runs),
    )
    z = zero_runs[0]
    check("全零 实镀量为0", approx(z["total_deposition"], 0.0, 1e-15))
    check("全零 终态余量为1", approx(z["final_residual"], 1.0, 1e-12),
          f"(residual={z['final_residual']:.10f})")
    check("全零 平衡误差~0", z["mass_balance_error"] <= BALANCE_TOL,
          f"(err={z['mass_balance_error']:.2e})")
    check("全零 无欠镀", all(s["underplating_time"] == 0.0 for s in z["segments"]))

    # 4. 参数校验
    bad_cases = [
        ("段数为0", {"grid": 32, "segments": []}),
        ("段数为5", {"grid": 32, "segments": [{"flux": 0, "duration": 0.05}] * 5}),
        ("通量越界", {"grid": 32, "segments": [{"flux": 4.5, "duration": 0.05}]}),
        ("时长越界", {"grid": 32, "segments": [{"flux": 1, "duration": 0.5}]}),
        ("负通量", {"grid": 32, "segments": [{"flux": -1, "duration": 0.05}]}),
        ("非法网格", {"grid": 16, "segments": [{"flux": 1, "duration": 0.05}]}),
    ]
    for name, payload in bad_cases:
        try:
            post(args.base, payload, expect=422)
            check(f"校验 {name} 返回422", True)
        except AssertionError as e:
            check(f"校验 {name} 返回422", False, str(e))

    # 5. 8192 格样例（固定物理步长 1e-4，秒级完成）
    payload = json.loads(json.dumps(SAMPLE))
    payload["grid"] = 8192
    r = post(args.base, payload)
    check("8192格 平衡≤1e-6", r["mass_balance_error"] <= BALANCE_TOL,
          f"(err={r['mass_balance_error']:.2e})")
    check("8192格 浓度非负", r["min_concentration"] >= 0.0,
          f"(min={r['min_concentration']:.3e})")
    # 与 128 格收敛值比对实镀总量（时间步长差异带来的小偏差）
    r128 = post(args.base, SAMPLE)
    check(
        "8192格 实镀总量与128格一致(1e-3)",
        abs(r["total_deposition"] - r128["total_deposition"]) <= 1e-3,
        f"(8192={r['total_deposition']:.6f}, 128={r128['total_deposition']:.6f})",
    )
    # 复镀段仍满足“先达设定再欠镀”
    seg2 = r["segments"][2]
    check(
        "8192格 复镀段先达设定再欠镀",
        len(seg2["underplating_intervals"]) == 1
        and seg2["underplating_intervals"][0][0] > 0.12,
        f"(iv={seg2['underplating_intervals']})",
    )

    # 5. 一槽水连续漂洗（8192 格，题给工况）
    r = post(args.base, RINSE_CASE, path="/rinse/calculate")
    check(
        "漂洗 连洗件数为3",
        r["consecutive_within_limit"] == RINSE_EXPECT_COUNT,
        f"(n={r['consecutive_within_limit']})",
    )
    check(
        "漂洗 首件带出量≈0.30652",
        abs(r["pieces"][0]["carryout"] - RINSE_EXPECT_FIRST) <= RINSE_TOL,
        f"(v={r['pieces'][0]['carryout']:.6f})",
    )
    check(
        "漂洗 第4件带出量≈0.40882",
        abs(r["pieces"][3]["carryout"] - RINSE_EXPECT_FOURTH) <= RINSE_TOL,
        f"(v={r['pieces'][3]['carryout']:.6f})",
    )
    check(
        "漂洗 64件后槽液浓度≈0.76281",
        abs(r["final_tank_concentration"] - RINSE_EXPECT_FINAL_TANK) <= RINSE_TOL,
        f"(v={r['final_tank_concentration']:.6f})",
    )
    check(
        "漂洗 逐件累计收支绝对差≤1e-6",
        r["max_mass_balance_error"] <= RINSE_BALANCE_TOL
        and all(p["mass_balance_error"] <= RINSE_BALANCE_TOL for p in r["pieces"]),
        f"(max={r['max_mass_balance_error']:.2e})",
    )
    check(
        "漂洗 件序列完整且序号递增",
        len(r["pieces"]) == 64
        and [p["index"] for p in r["pieces"]] == list(range(1, 65)),
    )
    # 前 4 件单调增：带出量与槽液浓度均随累计金属量上升
    seq = [p["carryout"] for p in r["pieces"][:4]]
    check(
        "漂洗 带出量单调递增",
        all(b > a for a, b in zip(seq, seq[1:])),
    )

    # 6. 漂洗参数校验
    bad_rinse = [
        ("槽容越界", {**RINSE_CASE, "tank_volume": 0.1}),
        ("漂洗时长越界", {**RINSE_CASE, "rinse_duration": 0.01}),
        ("件数为0", {**RINSE_CASE, "pieces": 0}),
        ("件数65", {**RINSE_CASE, "pieces": 65}),
        ("限值越界", {**RINSE_CASE, "carryout_limit": 1.5}),
        ("非法网格", {**RINSE_CASE, "grid": 16}),
    ]
    for name, payload in bad_rinse:
        try:
            post(args.base, payload, expect=422, path="/rinse/calculate")
            check(f"漂洗校验 {name} 返回422", True)
        except AssertionError as e:
            check(f"漂洗校验 {name} 返回422", False, str(e))

    # 7. 同工况重复调用读数一致
    r2 = post(args.base, RINSE_CASE, path="/rinse/calculate")
    check(
        "漂洗 重复调用读数一致",
        json.dumps(r, sort_keys=True) == json.dumps(r2, sort_keys=True),
    )

    # 8. 64 件与 1 件耗时比 ≤6（直接调用发布版二进制，各 3 次取最小）
    solver = os.environ.get(
        "PLATING_SOLVER_BIN",
        os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                     "build", "plating_solver"),
    )
    if os.path.exists(solver):
        def timed(pieces: int) -> float:
            payload = {**RINSE_CASE, "grid": 8192, "pieces": pieces}
            best = float("inf")
            for _ in range(3):
                t0 = time.perf_counter()
                subprocess.run([solver], input=json.dumps(payload).encode(),
                               capture_output=True, check=True)
                best = min(best, time.perf_counter() - t0)
            return best

        t1 = timed(1)
        t64 = timed(64)
        check(
            "漂洗 64件耗时≤1件的6倍",
            t64 <= RINSE_SPEEDUP_LIMIT * t1,
            f"(1件={t1:.3f}s, 64件={t64:.3f}s, 比={t64 / t1:.2f})",
        )
    else:
        check("漂洗 性能检查（未找到求解器，跳过）", True, f"({solver})")

    print("\n==== 总结 ====")
    if failures:
        print(f"失败 {len(failures)} 项：{failures}")
        return 1
    print("全部通过")
    return 0


if __name__ == "__main__":
    sys.exit(main())
