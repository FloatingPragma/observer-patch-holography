"""Predict the third receiver from local phases alone, with certified errors.

The only numerical linear algebra proposes weights. Every bound and displayed
decimal enclosure uses integer arithmetic on the deposited record intervals.
"""

import json
from fractions import Fraction as F
from math import factorial, isqrt
from pathlib import Path

import numpy as np

HERE = Path(__file__).parent
SCALE = 10**13
STOP = 32


def moments(f):
    """Twice Q and M in integer input units. Both are even in n."""
    q = [x + y for x, y in zip(f, [f[0]] + f[:-1], strict=True)]
    return q, [9 * (2 * q[k] - q[abs(k - 1)] - q[k + 1]) for k in range(len(q) - 1)]


def propose(row):
    """Real cosine fit with zero sum to cancel the static contribution."""
    i = np.arange(1, 513)
    # Keep a spread of delays across the whole sample.
    t = i[(i % 4 == 0) | (i % 23 == 1)]
    _, local = moments(row["self"])
    _, mixed = moments(row["mixed"])
    g = np.array(local, dtype=float)
    c = np.array(mixed, dtype=float)
    j = t[:, None]
    matrix = (g[t + j] + g[abs(t - j)]) / 2 - g[t] - g[j] + g[0]
    x, _, _, _ = np.linalg.lstsq(matrix, c[t] - c[0], rcond=1e-10)
    pos = {int(k): round(v * SCALE / 2) for k, v in zip(t, x, strict=True)}
    return {0: -2 * sum(pos.values()), **pos, **{-k: v for k, v in pos.items()}}


def autocorrelation(a):
    values = {}
    for j, x in a.items():
        for k, y in a.items():
            values[abs(j - k)] = values.get(abs(j - k), 0) + x * y
    return values


def root_upper(x):
    if x < 0:
        raise ValueError("Inconsistent calibration")
    u = 10**20
    return F(1 + isqrt((x.numerator * u * u) // x.denominator), u)


def interval(u, v, places=9):
    if u > v:
        raise ValueError("Empty interval")
    return [int(u * 10**places // 1), int(-((-v * 10**places) // 1))]


def certify(row, target, unit, coeff):
    """Residual squared, allowance and source norm, all from the calibration."""
    q, m = moments(row["self"])
    _, cross = moments(row["mixed"])
    _, mt = moments(target)
    ac = autocorrelation(coeff)
    l1 = F(sum(map(abs, coeff.values())), SCALE)

    def form(table):
        return F(sum(v * table[j] for j, v in ac.items()), 2 * unit * SCALE**2)

    sq = (
        F(mt[0], 2 * unit)
        - F(sum(v * cross[abs(j)] for j, v in coeff.items()), unit * SCALE)
        + form(m)
    )
    slack = 36 * (1 + l1) ** 2 / unit
    error = root_upper(sq + slack)
    norm = root_upper(form(q) + l1**2 / unit)
    return ac, l1, error, norm


def exponential(x, y):
    """Approximate exp(x+iy) with absolute error below 1e-22.

    Round to a common denominator, then use the integral Taylor remainder
    on the segment with nonpositive real part.
    """
    unit = 10**26
    if x > 0:
        raise ValueError("Positive log visibility")
    a, b = int(x * unit), int(y * unit)
    if a * a + b * b > (5 * unit) ** 2 or F(5**61, factorial(61)) >= F(1, 10**23):
        raise ArithmeticError("Taylor budget too small")
    r, s, d = 1, 0, 1
    for k in range(60, 0, -1):
        d *= k * unit
        r, s = d + a * r - b * s, a * s + b * r
    return F(r, d), F(s, d)


def predict(row, target, unit, coeff, occupation=1):
    if not 0 <= occupation <= 1:
        raise ValueError("Unknown occupation ceiling")
    ac, l1, error, norm = certify(row, target, unit, coeff)
    # 18/sqrt(3) < 10.4. Each -log visibility and scaled increment
    # has radius 1/unit. The recurrence starts at exact phase 1/12.
    bound = F(104, 10) * (1 + 2 * occupation) * error * (1 + norm) + 1350 * l1**2 / unit
    _, m = moments(row["self"])
    check = 537
    mixed = F(sum(v * m[abs(check + j)] for j, v in coeff.items()), 2 * unit * SCALE)
    width = root_upper(F(m[0] + 72, 2 * unit)) * error + 36 * l1 / unit
    f = row["self"]
    out = {
        "coefficient_l1_upper": interval(l1, l1, 4)[1] / 1e4,
        "residual_upper": interval(0, error, 10)[1] / 1e10,
        "source_norm_upper": interval(0, norm, 6)[1] / 1e6,
        "covariance_error_upper": interval(0, bound, 10)[1] / 1e10,
        "mixed_537": interval(mixed - width, mixed + width),
        "probability_error_upper": interval(
            0, bound * STOP**2 / 1296 + F(1, 10**22), 10
        )[1]
        / 1e10,
        "signals": {},
    }
    denom = unit * SCALE**2

    # Use even weights, so the real parts use |n+-j|, imaginary parts use
    # the signs of n+-j. The two signs carry half the lag-autocorrelation.
    def component(v, n):
        k = abs(n)
        re = 324 * (v[k + 1] + v[abs(k - 1)] - 2 * v[k])
        im = 27 * (f[k] - f[k - 1]) if k else 0
        return re, im if n >= 0 else -im

    for name, v in row["signals"].items():
        real = imag = 0
        values = []
        for lag in range(STOP):
            re = im = 0
            for j, w in ac.items():
                r, s = component(v, lag + j)
                t, u = component(v, lag - j)
                re += w * (r + t)
                im += w * (s + u)
            if lag == 0:
                dr, di = re // 2, 0
            else:
                dr += re
                di += im
            real += dr
            imag += di
            n = lag + 1
            x = F(-max(real, 0), 648 * denom)
            y = F(-n, 12) - F(imag, 648 * denom)
            r, s = exponential(x, y)
            radius = bound * n * n / 1296 + F(1, 10**22)
            values.append(
                [interval(t - radius, t + radius) for t in ((1 + r) / 2, (1 - s) / 2)]
            )
        out["signals"][name] = values
    return out


def report(data, fits):
    merged = {}
    for name, row in data["sources"].items():
        fit = {int(k): v for k, v in fits[name].items()}
        merged[name] = predict(row, data["target_initial"], data["unit"], fit)
    return {
        "units": "All intervals have integer endpoints in units of 1e-9. The common occupation ceiling is one. Signals list phase and quadrature hits at stops 1 to 32. Mixed entries are response Gram values at lag 537.",
        "observers": merged,
    }


if __name__ == "__main__":
    data = json.loads((HERE / "phase_records.json").read_bytes())
    fits = json.loads((HERE / "phase_filters.json").read_bytes())
    print(json.dumps(report(data, fits), indent=2))
