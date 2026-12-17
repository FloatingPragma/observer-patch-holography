"""One-clock conditional radar test. Synthetic controls, no World trajectory supplied."""

import json
from fractions import Fraction as F
from itertools import pairwise
from math import sqrt
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp

OUT = Path(__file__).with_suffix(".json")
PER_MARK = 32
STEP = F(1, 2 * PER_MARK)
TICK = F(1, 2**38)
STRIDE = int(STEP / TICK)
EXAMPLES = {
    "flat": (0.0, 0.0, 0.0),
    "uniform": (0.0, 0.01, 0.0),
    "extended": (0.0, 0.01, 0.02),
    "compact": (0.08, 0.0, 0.0),
    "mixed": (0.08, 0.01, 0.02),
    "opposite": (-0.02, 0.01, 0.02),
}


def mirror(m, curvature, linear, energy_sq=1.6):
    """Track a geodesic and assign each event a pair of static echo marks."""

    def f(r):
        return 1 - 2 * m / r - curvature * r**2 - 2 * linear * r

    n = sqrt(f(1))

    def rate(_, z):
        a = f(z[0])
        speed = sqrt(1 - a / energy_sq)
        return [a * speed / n, speed]

    t = np.arange(5 * PER_MARK + 1) * float(STEP)
    z = solve_ivp(
        rate, (0, t[-1]), [1, 0], t_eval=t, method="DOP853", rtol=4e-14, atol=1e-15
    )
    assert z.success
    ticks = np.rint(z.y[1] / float(TICK)).astype(np.int64)
    return np.diff(ticks).tolist()


def divdiff(x, y):
    """Successive divided differences, two adjacent windows of four."""
    for k in range(1, 4):
        y = [(b - a) / (x[j + k] - x[j]) for j, (a, b) in enumerate(pairwise(y))]
    return y


def bound(x, y, eps_x, eps_y):
    """Exact rational interval arithmetic. Each interval is expanded independently."""
    nums = [(v - eps_y, v + eps_y) for v in y]
    for k in range(1, 4):
        nxt = []
        for j, ((a, b), (c, d)) in enumerate(pairwise(nums)):
            gap = x[j + k] - x[j]
            if gap <= 2 * eps_x:
                raise ValueError("Cannot order the stations at this resolution.")
            q = [
                n / den
                for n in [c - b, d - a]
                for den in [gap - 2 * eps_x, gap + 2 * eps_x]
            ]
            nxt.append((min(q), max(q)))
        nums = nxt
    return nums


def observe(increments, delta=TICK, lipschitz=F(11, 100), jerk=F(18, 100)):
    """Data are radar range increments in ticks. The final mark stays out."""
    if len(increments) != 4 * PER_MARK or not all(0 < q < STRIDE for q in increments):
        raise ValueError("Need an outward timelike track through mark five only.")
    # A midpoint displaced by delta moves the true range by at most delta.
    ev = jerk * STEP**2 / 3 + 8 * delta / STEP
    ep = ev * (2 + ev)
    es = len(increments) * (3 * lipschitz**2 * STEP**3 / 4 + 8 * delta)
    v0 = F(3 * increments[0] - increments[1], 2 * STRIDE)
    xs, ps = [F(0)], [1 - v0**2]
    ss = 0
    for i, q in enumerate(increments, 1):
        ss += q * (STRIDE**2 - q * q)
        if i % PER_MARK == 0:
            v = F(3 * q - increments[i - 2], 2 * STRIDE)
            xs.append(ss * TICK / STRIDE**2)
            ps.append(1 - v**2)
    return xs, ps, es, ep


def identify(increments):
    xs, ps, es, ep = observe(increments)
    d, e = divdiff(xs, ps)
    bounds = bound(xs, ps, es, ep)
    lo, hi = bounds[0]
    result = {
        "third": [float(d), float(e)],
        "intervals": [[float(a), float(b)] for a, b in bounds],
        "sign": 1 if lo > 0 else -1 if hi < 0 else None,
    }
    if result["sign"] is None or (
        bounds[0][0] <= bounds[1][1] and bounds[1][0] <= bounds[0][1]
    ):
        return result
    # Point inversion only. The sign test above alone has interval certification.
    c = (e * xs[4] - d * xs[0]) / (d - e)
    b = d
    for x in xs[:4]:
        b *= x + c
    a0, a1, a2 = np.linalg.solve(
        [[1, -float(x + c), -(float(x + c) ** 2)] for x in xs[:3]],
        [float(p + b / (x + c)) for x, p in zip(xs[:3], ps[:3], strict=True)],
    )
    c, b = float(c), float(b)
    if c <= 0 or a0 <= 0:
        raise ValueError("Invalid inferred centre or energy.")
    result["ratios"] = [b / (2 * a0 * c), a2 * c * c / a0, a1 * c / (2 * a0)]
    result["offset"] = c

    def track(_, pair):
        x = c + pair[0]
        p = a0 - b / x - a1 * x - a2 * x * x
        if not 0 < p < 1:
            raise ValueError("Forecast left the outward branch.")
        v = sqrt(1 - p)
        return [p * v, v]

    forecast = solve_ivp(
        track, (0, 2.5), [0, 0], method="DOP853", rtol=1e-12, atol=1e-14
    )
    assert forecast.success
    result["held_range"] = float(forecast.y[1, -1])
    return result


def report():
    cases = {}
    for name, params in EXAMPLES.items():
        raw = mirror(*params)
        result = identify(raw[: 4 * PER_MARK])
        result["actual_range"] = float(TICK * sum(raw))
        cases[name] = {"inputs": params, "delta_rho_ticks": raw, "result": result}
    return {
        "scope": "Synthetic geodesic echoes only",
        "time_tick": float(TICK),
        "midpoint_stride_ticks": STRIDE,
        "cases": cases,
    }


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), separators=(",", ":")) + "\n")
