"""Decode the two clocks and compare phase and signed pulse records offline."""

from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from pathlib import Path
from math import acos, cos, pi, sqrt, log
from cmath import phase
from decimal import Decimal, localcontext
import json

HERE = Path(__file__).resolve().parent
WINDOW = range(1, 9)


def line_ratio(line, s, w):
    # Exact second-to-first ratio at w=h².
    x = 1 - line * w / 2
    a, b = 1, x
    for _ in range(s):
        a, b = b, 2 * x * b - a
    return 2 + 2 * a


def interval(v):
    with localcontext() as c:
        c.prec = 42
        d = Decimal(str(v))
        pad = Decimal("3e-13")
        if not pad < d < 1 - pad:
            raise ValueError("lost or absent fringe")
        return F(-(d + pad).ln()) - F(1, 10**39), F(-(d - pad).ln()) + F(1, 10**39)


@lru_cache(None)
def boxes(line, v1, v2):
    """Bracket all feasible spacings and w, including every alias branch."""
    a, b = interval(v1)
    c, d = interval(v2)
    # Round outwards on a rational grid.
    scale = 10**10
    low = F((scale * c) // b, scale)
    high = F(1 + (scale * d) // a, scale)
    if not 0 < low < high < 4:
        raise ValueError("unresolved loss ratio")
    out = []
    for s in WINDOW:
        roots = []
        for r in (low, high):
            angle = acos(float(r / 2 - 1))
            xs = []
            for i in range(s):
                mid = round(10**15 * 2 * (1 - cos((angle + 2 * pi * i) / s)) / line)
                left, right = F(mid - 5, 10**15), F(mid + 5, 10**15)
                assert (line_ratio(line, s, left) - r) * (
                    line_ratio(line, s, right) - r
                ) < 0
                xs.append((left, right))
            roots.append(sorted(xs))
        # Each degree-s polynomial has s distinct bracketed roots. Since
        # 0 < low < high < 4, every allowed strip lies between a pair.
        last = 0
        for first, second in zip(*roots, strict=True):
            (x, y), (z, w) = sorted((first, second))
            assert last < x < y < z < w < F(4, line)
            last = w
            if x < F(4, 9):
                out.append((s, x, min(F(4, 9), w)))
    return out


def solve(a, b):
    return [
        (s, t, max(x, u), min(y, v))
        for (s, x, y), (t, u, v) in product(boxes(6, *a), boxes(7, *b))
        if max(x, u) <= min(y, v)
    ]


def sample(table, n, noise):
    return [table[n - 1][noise], table[2 * n - 1][noise]]


def clock_summary(probes, w):
    widths, misses, singles = [], [], set()
    for k, table in enumerate(probes):
        for n, noise in product(WINDOW, (0, 1)):
            v1, v2 = sample(table, n, noise)
            ratio = log(v2) / log(v1)
            assert abs(ratio - float(line_ratio(6 + k, n, w))) < 1e-7
            third = -log(v1) * (ratio - 1) ** 2
            misses.append(abs(third + log(table[3 * n - 1][noise])))
            singles.add(len(boxes(6 + k, v1, v2)))
    for s, t, i, j in product(WINDOW, WINDOW, (0, 1), (0, 1)):
        pairs = solve(sample(probes[0], s, i), sample(probes[1], t, j))
        assert len(pairs) == 1
        a, b, lo, hi = pairs[0]
        assert (a, b) == (s, t) and lo <= w <= hi
        widths.append(float(hi - lo))
    assert min(singles) > 1 and max(misses) < 1e-5
    return dict(
        schedules=len(widths),
        single_aliases=[min(singles), max(singles)],
        maximum_h_squared_width=max(widths),
        third_loss_error=max(misses),
    )


def phases(probes, fringes, w):
    def z(p):
        return complex(2 * p[0] - 1, p[2] - p[1])

    def angle(x):
        return (x + pi) % (2 * pi) - pi

    offsets, gains, errors = [], [], []
    for k, table in enumerate(probes):
        x = 1 - (6 + k) * w / 2
        size = (6, 28)[k]
        tangent = sqrt((1 - x) / (1 + x))
        u, v = 1, 2 * x
        for n, row in enumerate(table):
            for noise, (a, b) in enumerate(row):
                m = fringes[k][n][noise]
                assert all(0 <= p <= 1 for p in a + b)
                assert abs(abs(z(a)) - m) < 1e-11 and abs(abs(z(b)) - m) < 1e-11
                measured = -phase(z(b) / z(a))
                if n == 0:
                    # Circular noise can only increase loss.
                    cap = -2 * log(m) / (size * tangent)
                    assert cap * size < 3 * pi
                    gs = [
                        (measured + 2 * pi * j) / size
                        for j in (0, 1)
                        if 0 < (measured + 2 * pi * j) / size <= cap + 1e-9
                    ]
                    assert len(gs) == 1
                    gains.extend(gs)
                    offsets.append(measured)
                prediction = gains[0] * size * float(u)
                errors.append(abs(angle(prediction - measured)))
                if k == 1 and n == 0:
                    assert abs(angle(1.05 * prediction - measured)) > 0.2
            u, v = v, 2 * x * v - u
    assert max(errors) < 1e-5 and max(gains) - min(gains) < 1e-8
    return dict(
        first_negative_angles=offsets,
        gain=gains,
        maximum_error_rad=max(errors),
        measurements=len(errors),
    )


def arrivals(trace):
    return [
        next((i for i, x in enumerate(trace) if abs(x) > t), None)
        for t in (0, F(1, 1000), F(1, 10))
    ]


def delays(p, controls):
    direct = []
    for case, other in zip(p["cases"], reversed(p["cases"]), strict=True):
        sig = case["signals"]

        def diff(k):
            return [
                F(int(a) - int(b), 9**i)
                for i, (a, b) in enumerate(zip(sig[k], sig["ref"], strict=True))
            ]

        own = diff(str(case["source"]))
        assert own == diff("joint") == [-x for x in diff("reverse")]
        assert not any(diff(str(other["source"])))
        direct.append(arrivals(own))
    assert direct == [[1, 1, 1], [2, 2, 3]]
    runs = controls["runs"]
    for run in runs[:3]:
        assert not any(F(y) for _, y in run["records"])
    steps = [F(y) for _, y in runs[3]["records"]]
    assert arrivals(steps) == [8, 18, 40]
    times = []
    for run in runs[3:]:
        lag = run["lag"]
        if lag:
            assert run["shifted"]
        series = ([F(0)] * lag + steps)[:61:3]
        times.append(arrivals(series))
    for j in range(3):
        a, b, c, bad = (r[j] for r in times)
        assert (b - a, c - a) == (2, 4)
        assert bad == (a + 5 if a + 5 <= 20 else None)
    return dict(
        local_first=direct,
        relay_first=arrivals(steps),
        relay_threshold_values=[str(steps[i]) for i in arrivals(steps)],
        receiver_marks=times,
    )


def main():
    p = json.loads((HERE / "records.json").read_bytes())
    controls = json.loads((HERE / "controls.json").read_bytes())
    f = [case["fringes"] for case in p["cases"]]
    altered = [case["changed"] for case in controls["probes"]]
    # Estimate from two ratios, without assuming a step or sampling cadence.
    [(s, t, lo, hi)] = solve(sample(f[0], 1, 0), sample(f[1], 1, 0))
    w = ((lo + hi) / 2).limit_denominator(10000)
    assert lo <= w <= hi and hi - lo < F(17, 10**12)
    return dict(
        estimated_h_squared=str(w),
        clock=clock_summary(f, F(1, 9)),
        change=clock_summary(altered, F(4, 25)),
        phase=phases([c["blanks"] for c in controls["probes"]], f, w),
        timing=delays(p, controls),
    )


if __name__ == "__main__":
    print(json.dumps(main(), indent=2))
