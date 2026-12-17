"""Certified low energies and one-lag bounds for one full SU(3) square.

The sparse diagonalization only finds candidate vectors. The checks use
integer residuals, interval elimination and a lower bound on the entire
omitted tail. Energies are eigenvalues of K=aH and g=1/k.
"""

import json
from fractions import Fraction as F
from math import isqrt

import numpy as np
from scipy.sparse import coo_matrix, diags
from scipy.sparse.linalg import eigsh


def sites(cut):
    return [(p, n - p) for n in range(cut + 1) for p in range(n + 1)]


def neighbours(p, q):
    for i, j in (
        (p + 1, q),
        (p, q + 1),
        (p - 1, q + 1),
        (p + 1, q - 1),
        (p - 1, q),
        (p, q - 1),
    ):
        if i >= 0 and j >= 0:
            yield i, j


def diag(p, q):
    return 2 * (p * p + p * q + q * q + 3 * p + 3 * q)


def candidates(k):
    """A finite Ritz problem. No spectral claim depends on solver accuracy."""
    cut = 12 * k
    nodes = sites(cut)
    index = {x: i for i, x in enumerate(nodes)}
    u, v = zip(
        *(
            (i, index[y])
            for i, x in enumerate(nodes)
            for y in neighbours(*x)
            if y in index
        )
    )
    edges = coo_matrix((-k * k * np.ones(len(u)), (u, v)), shape=(len(nodes),) * 2)
    H = edges + diags([6 * k * k + diag(p, q) / (3 * k * k) for p, q in nodes])
    v0 = np.cos(np.arange(len(nodes)) * 0.53)
    _, vec = eigsh(H.tocsc(), k=2, sigma=0.0, which="LM", v0=v0)
    return [
        {x: round(float(c) * 2**55) for x, c in zip(nodes, col, strict=True)}
        for col in vec.T
    ]


def quotient_bounds(b, c, a):
    """Enclose b*c/a, rounded outwards on the common integer grid."""
    if a[0] <= 0 <= a[1]:
        raise ArithmeticError("Sign of LDL pivot unresolved")
    ac, ad, bc, bd = b[0] * c[0], b[0] * c[1], b[1] * c[0], b[1] * c[1]
    low = min(ac, ad, bc, bd)
    high = max(ac, ad, bc, bd)
    if a[1] < 0:
        low, high = -high, -low
        a = (-a[1], -a[0])
    return low // (a[1] if low >= 0 else a[0]), -(
        (-high) // (a[0] if high >= 0 else a[1])
    )


def inertia(k, cut, threshold=F(25, 2), bits=192):
    """Inertia of the lower finite form at threshold by congruence.

    Delete the two outgoing differences of every outer vertex. Keep
    the axis boundary potentials. Delete every remaining exterior
    difference as well. The exterior electric cost alone exceeds the
    threshold. Count negative pivots on the interior using intervals.
    """
    if k <= 0 or F((cut + 1) ** 2, 2 * k * k) <= threshold:
        raise ValueError("Insufficient exterior lower bound")
    scale = 3 * k * k * threshold.denominator
    grid = 1 << bits
    nodes = sites(cut)
    index = {x: i for i, x in enumerate(nodes)}
    rows = []
    for i, (p, q) in enumerate(nodes):
        val = (
            diag(p, q) * threshold.denominator
            + scale * (6 - 2 * (p + q == cut)) * k * k
            - scale * threshold
        ) * grid
        row = {i: (int(val), int(val))}
        for y in neighbours(p, q):
            j = index.get(y, i)
            if j < i:
                row[j] = (-grid * scale * k * k,) * 2
        rows.append(row)
    negative = 0
    while rows:
        pivot_row = rows.pop()
        a = pivot_row.pop(len(rows))
        if a[0] <= 0 <= a[1]:
            raise ArithmeticError("Increase precision or change separating threshold")
        negative += a[1] < 0
        keys = sorted(pivot_row)
        for r, i in enumerate(keys):
            b = pivot_row[i]
            for j in keys[: r + 1]:
                lo, hi = quotient_bounds(b, pivot_row[j], a)
                u, v = rows[i].get(j, (0, 0))
                rows[i][j] = (u - hi, v - lo)
    return negative


def magnetic(k, vec):
    """Apply V to a finitely supported vector with all outgoing edges."""
    out = {}
    for site, d in vec.items():
        out[site] = out.get(site, 0) + 6 * k * k * d
        for y in neighbours(*site):
            out[y] = out.get(y, 0) - k * k * d
    return out


def dot(x, y):
    return sum(c * y.get(i, 0) for i, c in x.items())


def sqrt_upper(x):
    if x < 0:
        raise ValueError("Negative squared norm")
    scale = 10**24
    return F(isqrt((x.numerator * scale**2) // x.denominator) + 1, scale)


def residual(k, vec):
    v = magnetic(k, vec)
    h = {site: 3 * k * k * c + diag(*site) * vec.get(site, 0) for site, c in v.items()}
    norm = dot(vec, vec)
    mean = F(dot(h, vec), 3 * k * k * norm)
    return mean, sqrt_upper(F(dot(h, h), 9 * k**4 * norm) - mean**2)


def exp_minus(x):
    """Rational enclosure of exp(-x) for 0<=x<=4 by alternating sums."""
    if not 0 <= x <= 4:
        raise ValueError("Time argument out of bounds")
    total = term = F(1)
    for i in range(1, 41):
        term *= -x / i
        total += term
    return total - term * x / 41, total


def interval(lo, hi, places=8):
    scale = 10**places
    if lo > hi:
        raise ArithmeticError("Reversed enclosure")
    return [int(lo * scale // 1), int(-((-hi * scale) // 1))]


def certify(k):
    threshold = F(25, 2)
    if inertia(k, 6 * k, threshold) != 2:
        raise ArithmeticError("No two-level certificate at this threshold")
    q0, q1 = candidates(k)
    m0, r0 = residual(k, q0)
    m1, r1 = residual(k, q1)
    gap_min = m1 - r1 - m0 - r0
    gap_max = m1 + r1 - m0 + r0
    if gap_min <= 0 or m1 + r1 >= threshold:
        raise ArithmeticError(
            "Two residual intervals must separate below the threshold"
        )
    # After phase alignment the eigenvector errors are bounded by
    # sqrt(2)*residual/distance to all the other spectral points.
    e0 = 2 * r0 / (m1 - r1 - m0)
    e1 = 2 * r1 / min(m1 - m0 - r0, threshold - m1)
    v = magnetic(k, q0)
    scale = 12 * k * k
    variance = F(dot(v, v), dot(q0, q0)) - F(dot(v, q0), dot(q0, q0)) ** 2
    overlap = F(dot(v, q1) ** 2, dot(q0, q0) * dot(q1, q1))
    # For Var(V), minimize <(V-c)^2> over 0<=c<=scale.
    width = 2 * scale * scale * e0
    error = 2 * scale * scale * (e0 + e1)
    if variance <= width or overlap <= error:
        raise ArithmeticError("Insufficient accuracy in the plaquette contrast")
    weight = (overlap - error) / (variance + width)
    if not 0 < weight <= 1:
        raise ArithmeticError("Invalid lower bound for the first spectral weight")
    low = weight * exp_minus(gap_max / 4)[0]
    high = exp_minus(gap_min / 4)[1]
    return {
        "k": k,
        "energies": [interval(m0 - r0, m0 + r0), interval(m1 - r1, m1 + r1)],
        "gap": interval(gap_min, gap_max),
        "magnetic_variance": interval(variance - width, variance + width),
        "normalized_first_weight_at_least": interval(weight, weight)[0],
        "normalized_lag_quarter": interval(low, high),
    }


def report():
    return {
        "domain": "One open square in the physical character space of SU(3). K=aH, g=1/k. No volume or continuum extrapolation.",
        "units": "All enclosure endpoints and lower weights are integers in units of 1e-8.",
        "third_energy_lower": "25/2",
        "examples": [certify(k) for k in (2, 3, 4, 6, 8)],
    }


if __name__ == "__main__":
    print(json.dumps(report(), indent=2))
