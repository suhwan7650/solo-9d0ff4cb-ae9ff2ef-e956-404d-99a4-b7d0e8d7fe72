"""纯 Python 参考求解器：与 C++ 实现同方案的独立交叉验证版本。

单元中心有限体积 + 隐式 Euler（全单元铺到边界，体积均为 dx），
r=dt/dx^2。离散方程：
  内部 i    : (1+2r)c_i - r c_{i-1} - r c_{i+1} = old_i
  左 Neumann: (1+ r)c_0 - r c_1 = old_0 - r*dx*J
  左 c_s=0  : (1+3r)c_0 - r c_1 = old_0，实际 J=2c_0/dx
  右 c_R=1  : (1+3r)c_{N-1} - r c_{N-2} = old_{N-1} + 2r，J_R=2(1-c)/dx
N 行求和即离散守恒：dx*sum(c'-c) = (J_R - J_左)*dt。

用法：echo '<请求JSON>' | python -I ref_solver.py
"""
from __future__ import annotations

import json
import sys


def thomas(a, b, c, d):
    n = len(b)
    a = a[:]; b = b[:]; c = c[:]; d = d[:]
    a[0] = 0.0
    c[-1] = 0.0
    cp = [0.0] * n
    dp = [0.0] * n
    cp[0] = c[0] / b[0]
    dp[0] = d[0] / b[0]
    for i in range(1, n):
        den = b[i] - a[i] * cp[i - 1]
        if i < n - 1:
            cp[i] = c[i] / den
        dp[i] = (d[i] - a[i] * dp[i - 1]) / den
    x = [0.0] * n
    x[-1] = dp[-1]
    for i in range(n - 2, -1, -1):
        x[i] = dp[i] - cp[i] * x[i + 1]
    return x


def solve(n, segments):
    dx = 1.0 / n
    target_dt = 1e-4 if n >= 256 else 0.25 * dx * dx
    u = [1.0] * n
    t = 0.0
    dep_total = repl_total = 0.0
    seg_out = []
    min_c = 1.0
    for seg in segments:
        jset = seg["flux"]
        dur = seg["duration"]
        steps = max(1, round(dur / target_dt))
        dt = dur / steps
        r = dt / (dx * dx)
        dep = repl = under_t = 0.0
        under = False
        ivs = []
        cs_old = u[0] - 0.5 * dx * jset

        def template():
            return (
                [0.0] + [-r] * (n - 1),
                [1.0 + 2.0 * r] * n,
                [-r] * (n - 1) + [0.0],
            )

        for _ in range(steps):
            t0 = t
            a, b, c = template()
            d = u[:]
            uold = u[:]
            b[0] = 1.0 + r
            b[-1] = 1.0 + 3.0 * r
            d[-1] += 2.0 * r
            j = 0.0
            if jset > 0.0:
                d[0] -= r * dx * jset
                u = thomas(a, b, c, d)
                if u[0] - 0.5 * dx * jset < 0.0:
                    a, b, c = template()
                    d = uold[:]
                    u = uold[:]
                    b[0] = 1.0 + 3.0 * r
                    b[-1] = 1.0 + 3.0 * r
                    d[-1] += 2.0 * r
                    u = thomas(a, b, c, d)
                    j = min(max(2.0 * u[0] / dx, 0.0), jset)
                else:
                    j = jset
            else:
                u = thomas(a, b, c, d)
            jr = max(2.0 * (1.0 - u[-1]) / dx, 0.0)
            min_c = min(min_c, min(u))

            under_now = jset > 0.0 and j < jset
            cs_new = u[0] - 0.5 * dx * j
            if under_now and not under:
                if cs_old > cs_new and cs_old > 0.0:
                    frac = min(max(cs_old / (cs_old - cs_new), 0.0), 1.0)
                else:
                    frac = 0.0
                ivs.append([t0 + frac * dt, -1.0])
                under = True
            elif not under_now and under:
                ivs[-1][1] = t0
                under = False
            cs_old = cs_new
            dep += j * dt
            repl += jr * dt
            t += dt
        if under:
            ivs[-1][1] = t
        for s0, s1 in ivs:
            under_t += s1 - s0
        dep_total += dep
        repl_total += repl
        seg_out.append(
            {
                "actual_deposition": dep,
                "underplating_time": under_t,
                "replenishment": repl,
                "underplating_intervals": ivs,
            }
        )
    mass = dx * sum(u)
    return {
        "grid": n,
        "segments": seg_out,
        "total_deposition": dep_total,
        "total_replenishment": repl_total,
        "final_residual": mass,
        "mass_balance_error": abs(1.0 + repl_total - dep_total - mass),
        "min_concentration": min_c,
    }


def plating_profile(n, segments, target_dt=None):
    """按配方电镀，返回终态浓度剖面（每件液膜入槽时的初始分布）。"""
    dx = 1.0 / n
    if target_dt is None:
        target_dt = 1e-4 if n >= 256 else 0.25 * dx * dx
    u = [1.0] * n
    for seg in segments:
        jset = seg["flux"]
        dur = seg["duration"]
        steps = max(1, round(dur / target_dt))
        dt = dur / steps
        r = dt / (dx * dx)
        for _ in range(steps):
            a = [0.0] + [-r] * (n - 1)
            b = [1.0 + 2.0 * r] * n
            c = [-r] * (n - 1) + [0.0]
            d = u[:]
            uold = u[:]
            b[0] = 1.0 + r
            b[-1] = 1.0 + 3.0 * r
            d[-1] += 2.0 * r
            d[0] -= r * dx * jset
            un = thomas(a, b, c, d)
            if un[0] - 0.5 * dx * jset < 0.0:
                a = [0.0] + [-r] * (n - 1)
                b = [1.0 + 2.0 * r] * n
                c = [-r] * (n - 1) + [0.0]
                d = uold[:]
                b[0] = 1.0 + 3.0 * r
                b[-1] = 1.0 + 3.0 * r
                d[-1] += 2.0 * r
                un = thomas(a, b, c, d)
            u = un
    return u


def solve_rinse(n, segments, tank_volume, rinse_duration, pieces,
                carryout_limit, target_dt=None):
    """一槽水连续漂洗参考实现。

    每件把电镀终态剖面作为液膜初始浓度入槽；漂洗时工件侧无通量、
    膜外缘与槽液等浓度 c=C_tank。槽液体积 tank_volume、初始清水。
    漂洗对入槽槽液浓度 C0 是仿射映射：分别解 C0=0 与 C0=1 两组响应，
    再逐件递推。返回连续达标件数与逐件带出量、出槽槽液浓度。
    """
    dx = 1.0 / n
    profile = plating_profile(n, segments, target_dt)
    if target_dt is None:
        target_dt = 1e-4 if n >= 256 else 0.25 * dx * dx
    steps = max(1, round(rinse_duration / target_dt))
    dt = rinse_duration / steps
    r = dt / (dx * dx)
    a = [0.0] + [-r] * (n - 1)
    b = [1.0 + 2.0 * r] * n
    c = [-r] * (n - 1) + [0.0]
    b[0] = 1.0 + r
    b[-1] = 1.0 + 3.0 * r
    e = [0.0] * n
    e[-1] = 2.0 * r
    s1 = thomas(a, b, c, e)
    slope = dx * sum(s1)

    def trial(c0):
        u = profile[:]
        phi = c0
        mass = dx * sum(u)
        for _ in range(steps):
            s0 = thomas(a, b, c, u[:])
            m0 = dx * sum(s0)
            phi = (tank_volume * phi + mass - m0) / (tank_volume + slope)
            u = [s0[i] + phi * s1[i] for i in range(n)]
            mass = m0 + phi * slope
        return phi, mass

    alpha, base = trial(0.0)
    gamma, hi = trial(1.0)
    beta = gamma - alpha
    cslope = hi - base

    phi = 0.0
    count = 0
    still = True
    cum_in = 0.0
    cum_out = 0.0
    max_err = 0.0
    rows = []
    for i in range(1, pieces + 1):
        carryout = base + cslope * phi
        conc = alpha + beta * phi
        within = carryout <= carryout_limit
        if still and within:
            count = i
        else:
            still = False
        cum_in += dx * sum(profile)
        cum_out += carryout
        max_err = max(max_err, abs(cum_in - cum_out - tank_volume * conc))
        rows.append({
            "index": i,
            "carryout": carryout,
            "tank_concentration": conc,
            "within_limit": within,
            "mass_balance_error": abs(cum_in - cum_out - tank_volume * conc),
        })
        phi = conc
    return {
        "grid": n,
        "consecutive_within_limit": count,
        "final_tank_concentration": phi,
        "max_mass_balance_error": max_err,
        "input_mass": dx * sum(profile),
        "pieces": rows,
    }


if __name__ == "__main__":
    req = json.load(sys.stdin)
    if "tank_volume" in req:
        print(json.dumps(solve_rinse(
            req["grid"], req["segments"], req["tank_volume"],
            req["rinse_duration"], req.get("pieces", 64),
            req.get("carryout_limit", 1e9), req.get("_target_dt")), indent=2))
    else:
        print(json.dumps(solve(req["grid"], req["segments"]), indent=2))
