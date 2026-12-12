"""Direct opposite kicks and the frequency moment on the monitored nine."""

from fractions import Fraction as F
from hashlib import sha256
import json
from math import factorial, isqrt
from pathlib import Path

import numpy as np

from ..integer_balance import check as balance
from ..rank_motion import apparatus as app
from ..rank_motion.certify import difference, ratio, scaled
from ..rank_motion.travel import STEP, folded

HERE = Path(__file__).resolve().parent
WAITS = (0, 2**22, STEP, 2 * STEP)
SCALE = 10**16
PAD = F(1, 10**9)
RANKS = [
    [F(1 if h <= j else -1, 2) for h in range(10) for _ in range(3)] for j in range(9)
]
X = [sum(row) / 9 for row in zip(*RANKS)]


def dot(x, y):
    return sum(a * b for a, b in zip(x, y))


def sqrt_up(q):
    assert q >= 0
    return F(isqrt(int(q * 10**30)) + 1, 10**15)


def line(h, trial, sign):
    """Recheck the vector and energy with rational residuals in one parity."""
    x = [F(round(float(t) * SCALE), SCALE) for t in trial]
    assert x == [sign * t for t in x[::-1]]
    length = dot(x, x)
    assert abs(1 - length) < F(1, 10**12)
    y = [dot(row, x) / app.D for row in h.tolist()]
    mean = dot(x, y) / length
    variance = dot(y, y) / length - mean**2
    # Parity complement bound of rank_motion/PROOF.md, after removing
    # one compact coordinate in each parity.
    tau = F(int(min(h[0, 0], h[2, 2])), app.D) - F(1, 10)
    assert (21 - tau) / 10 > F(1, 4)
    assert tau - mean > F(1, 10)
    assert 2 * sqrt_up(variance) / (tau - mean) + abs(1 - length) < F(1, 10**12)
    return x, (mean - variance / (tau - mean), mean)


def moment(u, v, gap):
    """A common dial k = 9 gamma. Arbitrary frequency above 0.1 for the tail."""
    c = dot(u[3:], u[:-3]) / 81
    x = sum(i * j * k for i, j, k in zip(u, v, X))
    assert x > 0
    full = c - PAD / 81, c + PAD / 81
    low = 2 * gap[0] * (x - PAD) ** 2, 2 * gap[1] * (x + PAD) ** 2
    all_weight = sum((i * j) ** 2 for i, j in zip(u, X))
    assert (x - PAD) ** 2 > F(9997, 10000) * (all_weight + PAD)
    results = [full]
    for t in WAITS[1:]:
        extra = full[1] / (1 + F(t * t, 100))
        results.append(
            (low[0] / (1 + (gap[1] * t) ** 2), low[1] / (1 + (gap[0] * t) ** 2) + extra)
        )
    return results, low


def signal(gap, t):
    x = t * sum(gap) / 2
    assert 0 < x < 4
    a = sum((-1) ** j * x ** (2 * j + 1) / factorial(2 * j + 1) for j in range(14))
    err = x**28 / factorial(28) + t * (gap[1] - gap[0]) / 2
    assert 0 < a - err and err < PAD
    return a


def phases(n):
    # Double-angle formula for gamma = 2 atan(1/20). A common phase cancels.
    x, y = F(1), F(0)
    out = [(x, y)]
    for j in range(9 * n):
        x, y = (399 * x - 40 * y) / 401, (40 * x + 399 * y) / 401
        assert x * x + y * y == 1
        if (j + 1) % n == 0:
            out.append((x, y))
    return [q for q in reversed(out) for _ in range(3)]


def kick(u, v, n, gap, full):
    table = phases(n)

    def amplitude(z):
        return [sum(a * b * c for a, b, c in zip(z, u, row)) for row in zip(*table)]

    a, b = amplitude(u), amplitude(v)
    assert dot(a, b) == 0
    cross = a[0] * b[1] - a[1] * b[0]
    assert cross > 0
    tail = sqrt_up(1 - dot(a, a) - dot(b, b) + PAD)
    assert tail < F(14, 1000)
    dy = []
    for t in (STEP, 2 * STEP):
        sin = signal(gap, t)
        # Opposite kicks cancel even diagonal terms. Retain every
        # contribution from the orthogonal complement at arbitrary phases.
        intervals = []
        for axis in RANKS:
            r = sum(x * y * z for x, y, z in zip(axis, u, v))
            assert 0 < r < F(1, 2)
            centre = 2 * cross * r * sin
            err = (
                2 * tail * sqrt_up(F(1, 2) - 2 * (r - PAD) ** 2) + tail**2 / 2 + 4 * PAD
            )
            assert centre > err
            intervals.append((centre - err, centre + err))
        dy.append(intervals)
    cosine, sine = table[-4]
    return dy, dict(
        multiple=n,
        hand_left_minus_right=[round(float(-sine), 10), round(float(sine), 10)],
        vacancy_left_minus_right_x1e10=[
            scaled(
                [
                    2 * sine * (dot(u[k : k + 3], u[k + 3 : k + 6]) + shift)
                    for shift in (-PAD, PAD)
                ],
                10,
            )
            for k in range(0, 27, 3)
        ],
        all_energy_gain_x1e12=scaled([81 * z * (1 - cosine) for z in full], 12),
        off_pair_amplitude_ceiling=scaled([0, tail], 7)[1] / 10**7,
        each_rank_envelope_x1e6=[
            scaled([min(x[0] for x in row), max(x[1] for x in row)], 6) for row in dy
        ],
    )


def identity(u, v, p):
    # All waits. Even and odd contributions to each reflection-even
    # comparison add without relying on a measured propagation phase.
    tail = F(14, 1000)

    def floor(action, norm):
        a, b = action(u), action(v)
        assert a == a[::-1] and b == [-q for q in b[::-1]]
        minimum = min(dot(u, a), dot(v, b)) - PAD
        maximum = sqrt_up(max(dot(a, a), dot(b, b))) + PAD
        assert minimum > 0
        return (1 - tail**2) * minimum - 2 * tail * maximum - tail**2 * norm

    weights = [8, 1, 8] * 10

    def contrast(z):
        out = []
        for j in range(0, len(z), 3):
            block = z[j : j + 3]
            s = dot(weights[:3], block)
            out.extend(w * (s - 2 * w * x) for w, x in zip(weights[:3], block))
        return out

    # Discarding phases termwise can only increase the exchange lengths.
    w = (
        sqrt_up(max(sum((i * j) ** 2 for i, j in zip(weights, z)) for z in (u, v)))
        + PAD
    )
    margin = floor(contrast, 136)
    score = 7 + margin / (w + 8 * tail) ** 2
    assert score > F(73, 10)
    result = dict(score_lower_x1e6=int(score * 10**6))
    if not p:
        shells = []
        for radius in range(6):
            values = []
            for hole in range(10):
                sites = [x for x in range(10) if x != hole]
                for minority in range(3):
                    raw = sum(
                        3 * (i // 3 == minority) - 1
                        for i, y in enumerate(sites)
                        if abs(y - sites[4]) == radius
                    )
                    values.append(F(raw if radius < 2 else -raw, 9))

            def shell(z):
                return [x * y for x, y in zip(values, z)]

            bound = floor(shell, max(map(abs, values)))
            assert bound > F(1, 10000)
            shells.append(int(bound * 10**8))
        result["signed_shell_margin_x1e8"] = shells
    return result


def measure(p, a2):
    op, common = balance.average(p, a2)
    h, even, odd = folded(p, a2)
    assert np.array_equal(op - h, int(app.D * common) * np.eye(30, dtype=int))
    u, e = line(h, even[0], 1)
    v, f = line(h, odd[0], -1)
    gap = difference(f, e)
    assert gap[0] > 0
    totals, low = moment(u, v, gap)
    impulses = [kick(u, v, n, gap, totals[0]) for n in (1, 2)]
    report = dict(
        first_frequency_x1e18=scaled(gap, 18),
        all_wait=identity(u, v, p),
        full_curvature_x1e12=scaled(totals[0], 12),
        first_line_curvature_x1e18=scaled(low, 18),
        first_work_fraction_x1e10=scaled(ratio(low, totals[0]), 10),
        weighted_x1e18=[scaled(z, 18) for z in totals[1:]],
        pulses=[x[1] for x in impulses],
    )
    return totals, [x[0] for x in impulses], report


def duty(a2):
    n, u, neutral = measure(0, a2)
    p, v, positive = measure(1, a2)
    ratios = [ratio(x, y) for x, y in zip(p, n)]
    assert ratios[0][0] > 1 and ratios[1][0] > ratios[0][1]
    assert max(x[1] for x in ratios[2:]) < 1
    # Least margin over all nine ranks for each kick at each appointment.
    separation = []
    for left, right in zip(u, v):
        margins = []
        for j in range(2):
            a, b = (right[j], left[j]) if j == 0 else (left[j], right[j])
            bound = min(x[0] - y[1] for x, y in zip(a, b))
            assert bound > F(1, 1000)
            margins.append(int(bound * 10**6))
        separation.append(margins)
    return dict(
        electric_duty_twice=a2,
        N=neutral,
        P=positive,
        curvature_P_over_N_x1e6=[scaled(z, 6) for z in ratios],
        least_rank_margin_x1e6=separation,
        wide_positive_extra=balance.controls(a2)["wide_P_extra"],
    )


def refresh():
    data = app.check()
    assert np.array_equal(app.finite(1, 0, -2), app.finite(0, 0, 0))
    return dict(
        enrollment={
            k: data[k]
            for k in (
                "release",
                "manifest_sha256",
                "enrollment_sha256",
                "rim",
                "leg",
                "hand",
            )
        },
        design_sha256=sha256((HERE / "DESIGN.md").read_bytes()).hexdigest(),
        weighting_times=WAITS,
        rank_appointments=[STEP, 2 * STEP],
        readings=[duty(a2) for a2 in (2, 1)],
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    print(json.dumps(refresh(), indent=2))
