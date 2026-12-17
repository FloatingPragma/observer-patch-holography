"""SU(2) adjacent-square vacuum and local magnetic calibration.

Here a fundamental link costs 3. The magnetic term is b(2-x-y).
Overlaps are computed on the full orbit space using its polynomial moments.
Integer vectors propose low modes. Bounds include every omitted spin.
"""

import json
from collections import defaultdict
from fractions import Fraction as F
from functools import cache
from math import comb, factorial, lcm

import numpy as np
from scipy.linalg import eigh
from weak_square import exp_minus, interval, sqrt_upper


def labels(d):
    return [
        (i, j, s - i - j)
        for s in range(d + 1)
        for i in range(s + 1)
        for j in range(s - i + 1)
    ]


@cache
def radial(n, h):
    """Haar mean of x^(2n) (1-x^2)^h on unit S^3."""
    return F(
        factorial(2 * n) * factorial(2 * h + 2),
        2 * 4 ** (n + h) * factorial(n) * factorial(h + 1) * factorial(n + h + 1),
    )


@cache
def moment(i, j, k):
    """Given x,y the normalized dot of the two imaginary axes is uniform."""
    if (i + k) % 2 or (j + k) % 2:
        return F(0)
    return sum(
        F(comb(k, 2 * h), 2 * h + 1)
        * radial((i + k) // 2 - h, h)
        * radial((j + k) // 2 - h, h)
        for h in range(k // 2 + 1)
    )


def plus(a, b):
    return a[0] + b[0], a[1] + b[1], a[2] + b[2]


def electric(i, j, k):
    return (
        4 * i * (i + 2)
        + 4 * j * (j + 2)
        + 6 * k * (k + 2)
        + 2 * i * j
        + 6 * (i + j) * k
    )


def apply(poly, b):
    out = defaultdict(int)
    for (i, j, k), c in poly.items():
        out[i, j, k] += c * (electric(i, j, k) + 2 * b)
        out[i + 1, j, k] -= b * c
        out[i, j + 1, k] -= b * c
        if i >= 2:
            out[i - 2, j, k] -= 4 * i * (i - 1) * c
        if j >= 2:
            out[i, j - 2, k] -= 4 * j * (j - 1) * c
        if k >= 2:
            out[i, j, k - 2] -= 6 * k * (k - 1) * c
        if i * j:
            out[i - 1, j - 1, k + 1] -= 2 * i * j * c
        if i * k:
            out[i - 1, j + 1, k - 1] -= 6 * i * k * c
        if j * k:
            out[i + 1, j - 1, k - 1] -= 6 * j * k * c
    return {a: c for a, c in out.items() if c}


def forms(d, b):
    tags = labels(d)
    where = {k: i for i, k in enumerate(labels(d + 1))}
    g = np.array([[float(moment(*plus(j, k))) for k in where] for j in tags])
    h = np.zeros((len(where), len(tags)))
    for j, tag in enumerate(tags):
        for key, v in apply({tag: 1}, b).items():
            h[where[key], j] = v
    return g[:, : len(tags)], g @ h


def propose(d, b):
    g, h = forms(d, b)
    _, v = eigh(h, g, subset_by_index=(0, 2))
    return [
        {t: round(float(c) * 2**57) for t, c in zip(labels(d), col, strict=True)}
        for col in v.T
    ]


@cache
def kernel(d):
    vals = {a: moment(*a) for a in labels(d)}
    scale = lcm(*(x.denominator for x in vals.values()))
    return {a: int(scale * x) for a, x in vals.items() if x}, scale


def dot(u, v):
    tab, s = kernel(max(map(sum, u)) + max(map(sum, v)))
    return F(
        sum(x * y * tab.get(plus(i, j), 0) for i, x in u.items() for j, y in v.items()),
        s,
    )


def residual(q, b):
    h = apply(q, b)
    mass = dot(q, q)
    m = dot(q, h) / mass
    r = sqrt_upper(dot(h, h) / mass - m * m)
    return m, r


def inertia(d, b, t):
    """Bound the count below t by lowering the form on all interior modes."""
    bottom = F(5, 2) * (d + 1) ** 2 + 8 * (d + 1)
    if bottom <= t:
        raise ValueError("Tail unresolved")
    shift = t + F(4 * b * b) / (bottom - t)
    tags = labels(d)
    g = [[moment(*plus(i, j)) for i in tags] for j in tags]
    h = [[dot({i: 1}, apply({j: 1}, b)) for i in tags] for j in tags]
    a = [
        [v - shift * w for v, w in zip(row, grow, strict=True)]
        for row, grow in zip(h, g, strict=True)
    ]
    if any(a[i][j] != a[j][i] for i in range(len(a)) for j in range(i)):
        raise ArithmeticError("Nonsymmetric orbit form")
    scale = lcm(*(x.denominator for row in a for x in row))
    z = [[int(x * scale) for x in row] for row in a]
    prev = 1
    neg = 0
    for k in range(len(z)):
        pivot = z[k][k]
        if not pivot:
            raise ArithmeticError("Zero leading minor")
        neg += int(pivot * prev < 0)
        for i in range(k + 1, len(z)):
            for j in range(k + 1, i + 1):
                x, r = divmod(pivot * z[i][j] - z[i][k] * z[j][k], prev)
                if r:
                    raise ArithmeticError("Nonintegral elimination")
                z[i][j] = x
        prev = pivot
    return neg


def certificate(b, d=9, error=F(0)):
    """Work at integer reference b. Allow an interval of radius error.

    Drop the scalar shift 2(b_true-b). The remaining perturbation
    has norm <= 2*error on the entire Hilbert space.
    """
    threshold = 26
    if inertia(4, b, threshold) != 3:
        raise ArithmeticError("Need an isolated group of three energies")
    q = propose(d, b)
    energies = [residual(v, b) for v in q]
    ends = [(m - r - 2 * error, m + r + 2 * error) for m, r in energies]
    floor = threshold - 2 * error
    errors = []
    for i, (m, r) in enumerate(energies):
        if ends[i][1] >= (ends[i + 1][0] if i < 2 else floor):
            raise ArithmeticError("Unresolved spectral separation")
        dist = min(
            [floor - m] + [max(a - m, m - c) for j, (a, c) in enumerate(ends) if j != i]
        )
        errors.append(2 * (r + 2 * error) / dist)
    return q, ends, errors, floor


def input_centers(q, err, side):
    """Matrix elements in a one-face interferometer with two potential terms."""

    def average(tag):
        return dot(q, {tag: 1})

    x, y = side, 1 - side
    u = average((0, 0, 0))
    v = average((x, y, 0))
    private = average((2 * x, 2 * y, 0))
    other = average((y, x, 0))
    joint = average((1, 1, 0))
    norm = dot(q, q)
    n = 24 * u * v / norm
    a = 2 * (u * private - v * v) / norm
    w = 2 * (u * joint - v * other) / norm
    # Operator norms at most 6,1,1. Check the whole reported intervals.
    row = {}
    for label, z, bound in [("electric", n, 6), ("home", a, 1), ("neighbour", w, 1)]:
        t = round(z * 10**9)
        if abs(z - F(t, 10**9)) + 2 * bound * err > F(1, 10**9):
            raise ArithmeticError("Increase source precision")
        row[label] = t
    return row


def prepare():
    """Synthetic equal-time records from a specified two-face preparation."""
    q, _, errors, _ = certificate(6)
    return {
        "units": "Integer centers in units 1e-9. Each radius is one unit. Synthetic equal-time readings with an absolute error bound.",
        "observer_1": input_centers(q[0], errors[0], 1),
        "observer_10": input_centers(q[0], errors[0], 0),
    }


def infer(row, drop=False):
    k = row["electric"]
    d = row["home"] + (0 if drop else row["neighbour"])
    r = 1 if drop else 2
    if d <= r or k <= 1:
        raise ValueError("Calibration does not resolve two positive quantities")
    return F(k - 1, d + r), F(k + 1, d - r)


def probe(q, sign):
    """Multiply by (x + sign*y). The factor 1/2 enters only in the moments."""
    f = defaultdict(int)
    for a, v in q.items():
        f[plus(a, (1, 0, 0))] += v
        f[plus(a, (0, 1, 0))] += sign * v
    return dict(f)


def decay(x):
    # The held-out Euclidean lag is 1/2 in electric units.
    lo, hi = exp_minus(x / 4)
    return lo * lo, hi * hi


def predict(data):
    pair = [data[key] for key in ("observer_1", "observer_10")]
    bounds = [infer(r) for r in pair]
    left = max(b[0] for b in bounds)
    right = min(b[1] for b in bounds)
    if left > right:
        raise ArithmeticError("No common coefficient")
    b = round((left + right) / 2)
    err = max(abs(left - b), abs(right - b))
    q, levels, errors, floor = certificate(b, error=err)
    gaps = [(lo - levels[0][1], hi - levels[0][0]) for lo, hi in levels[1:]]
    norm = dot(q[0], q[0])

    def reading(sign):
        f = probe(q[0], sign)
        var = dot(f, f) / (4 * norm) - dot(f, q[0]) ** 2 / (4 * norm**2)
        # For an observable in [-1,1] minimize the second moment around
        # c in [-1,1]. The squared operator is bounded by 4.
        remainder = var + 8 * errors[0]
        lo = hi = F(0)
        for i, (a, c) in enumerate(gaps, 1):
            wt = dot(f, q[i]) ** 2 / (4 * norm * dot(q[i], q[i]))
            width = 2 * (errors[0] + errors[i])
            low = max(F(0), wt - width)
            remainder -= low
            lo += low * decay(c)[0]
            hi += (wt + width) * decay(a)[1]
        if remainder < 0:
            raise ArithmeticError("Inconsistent spectral mass")
        return lo, hi + remainder * decay(floor - levels[0][1])[1]

    pos, neg = reading(1), reading(-1)
    return {
        "domain": "Two adjacent SU(2) faces on the full invariant space. One fundamental link costs 3. Delayed comparison is centered at Euclidean lag 1/2. Endpoints in 1e-10.",
        "coupling": interval(left, right, 10),
        "drop_neighbour": [interval(*infer(r, True), 10) for r in pair],
        "first_gaps": [interval(*gap, 10) for gap in gaps],
        "sum_half": interval(*pos, 10),
        "difference_half": interval(*neg, 10),
        "cross": interval(pos[0] - neg[1], pos[1] - neg[0], 10),
    }


if __name__ == "__main__":
    from pathlib import Path

    print(
        json.dumps(
            predict(
                json.loads(
                    (
                        Path(__file__).parent / "receipts" / "shared_inputs.json"
                    ).read_text()
                )
            ),
            indent=2,
        )
    )
