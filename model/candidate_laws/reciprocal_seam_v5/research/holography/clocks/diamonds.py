"""Exact enclosure of a common volume scale from repeated interval counts."""

from fractions import Fraction as F
from math import cosh, factorial, log, tanh

from .readings import require

SIZES = [2**j for j in range(7)]


def enclosure(x, digits=9):
    scale = 10**digits
    return [int(x * scale // 1), int(-((-x * scale) // 1)), scale]


def response(x):
    """Outward rational bounds for log cosh(x) - tanh(x)^2/2."""
    require(0 < x <= F(32, 5), "response domain")
    # w=exp(-2x). Compute a short alternating series before squaring.
    s = -x / 16
    high = sum(s**k / factorial(k) for k in range(17))
    low = high + s**17 / factorial(17)
    scale = 10**24
    w0 = F(int((low**32) * scale), scale)
    w1 = F(int((high**32) * scale) + 1, scale)

    # f=x+log((1+w)/2)-(1-w)^2/(2(1+w)^2) increases in w.
    def estimate(w):
        t = (1 - w) / (3 + w)
        return (
            x
            - 2 * sum(t**k / k for k in range(1, 38, 2))
            - ((1 - w) / (1 + w)) ** 2 / 2
        )

    tail = 2 * F(1, 3) ** 39 / 39 / (1 - F(1, 9))
    lo, hi = estimate(w0) - tail, estimate(w1)
    require(0 < lo < hi, "series")
    return lo, hi


def flat(values, power):
    ratios = [F(n**power, v) for n, v in zip(SIZES, values, strict=True)]
    bottom, top = min(ratios), max(ratios)
    return (top - bottom) / (top + bottom)


def fit(values):
    """The endpoint crossing is guessed numerically and then proved exactly."""

    def approx(x):
        return log(cosh(x)) - tanh(x) ** 2 / 2

    low, high = 0.06, 0.10
    for _ in range(36):
        x = (low + high) / 2
        if approx(64 * x) * values[0] > approx(x) * values[-1]:
            low = x
        else:
            high = x
    center = round(10**9 * x)
    x0, x1 = F(center - 1, 10**9), F(center + 1, 10**9)
    a, b = response(x0)
    c, d = response(x1)
    require(
        response(64 * x0)[0] * values[0] > b * values[-1]
        and response(64 * x1)[1] * values[0] < c * values[-1],
        "outer equality",
    )
    lower = []
    upper = []
    for k, v in zip(SIZES[1:-1], values[1:-1], strict=True):
        lower.append(response(k * x1)[0] * values[0] / (d * v))
        upper.append(response(k * x0)[1] * values[0] / (a * v))
    # Every interior prediction lies above the common endpoint at the root.
    require(
        min(lower) > 1 and all(l <= u for l, u in zip(lower, upper, strict=True)),
        "interior bound",
    )
    i = lower.index(max(lower))
    require(all(i == j or lower[i] > u for j, u in enumerate(upper)), "peak")
    r, s = lower[i], upper[i]
    return {
        "x_interval_billionths": [center - 1, center + 1],
        "peak_multiple": SIZES[i + 1],
        "minimum_relative_error_billionths": [
            enclosure((r - 1) / (r + 1))[0],
            enclosure((s - 1) / (s + 1))[1],
        ],
    }


def compare(rows, step):
    points, pairs = zip(*(rows[str(k * step)] for k in SIZES), strict=True)
    pp = [F(p, k**4) for p, k in zip(pairs, SIZES, strict=True)]
    require(min(pp) == pp[0] < pp[-1] == max(pp), "pair extrema")
    return {
        "step": step,
        "multiples": SIZES,
        "point_counts": list(points),
        "pair_counts": list(pairs),
        "points_4d_de_sitter": fit(points),
        "points_4d_flat": str(flat(points, 4)),
        "points_3d_flat": str(flat(points, 3)),
        "pairs_4d_flat": str(flat(pairs, 4)),
        "pairs_terminal_over_short_prediction": str(F(pairs[-1], pairs[0] * 64**4)),
    }
