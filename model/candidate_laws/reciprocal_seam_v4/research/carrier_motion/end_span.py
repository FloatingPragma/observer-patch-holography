"""Certified local history inverse on the settled Level 2 two-tag guide.

The only floating step proposes integer weights. The proof checks those
weights by exact integer products against bounded approximations to the
two sets of local effects. The preparation used for a motion test never
enters the span calculation.
"""

import json
from fractions import Fraction as F
from itertools import combinations

import numpy as np

from . import support

N = 20
VISITS = 12
LABELS = ("vacant", "colour", "lower")
TIMES = list(combinations(range(VISITS + 1), 2))
M = 3 * (VISITS + 1) + 9 * len(TIMES)
S = 10**9
B = 10**6
ERR = F(12, 10**8)
TRI = np.triu_indices(N, 1)
DIMS = N * N


def masks(site):
    if site not in (0, 4):
        raise ValueError("Use a single endpoint")
    return np.array(
        [
            [int(site not in q), int(site == q[0]), int(site == q[1])]
            for q in support.PAIRS
        ],
        dtype=np.int64,
    ).T


def limit(m):
    """Upper bound for at most two endpoint interrogations per copy."""
    # At each first interrogation the three sectors have dimensions
    # 12,4,4. Future three-valued answers add at most two per stop.
    return sum(1 + 2 * l + 2 * min(16, 1 + 2 * l) for l in range(m + 1)) - 2 * int(
        m > 0
    )


def arithmetic():
    support.budget()
    assert N == len(support.PAIRS) and M == 741 and limit(11) < 400
    # One column after 48 updates, then a rounded matrix in operator norm.
    assert 4 * VISITS * F(5, 10**14) < F(25, 10**13)
    e = 5 * F(25, 10**13) + F(29, 2 * S)
    assert e < F(15, S)
    # Two successive matrix products. Rounding applies separately to
    # real and imaginary parts.  sqrt(2*20*20) is less than 29.
    k = e * (2 + e) + F(29, 2 * S)
    assert k < F(45, S)
    assert k * (2 + k) + F(29, 2 * S) < ERR
    # By Cauchy-Schwarz each complex dot product, even a partial real
    # or imaginary sum, is bounded by the product of row/column norms.
    assert 2 * S**2 + S < 2**63


def powers():
    """Integer Taylor propagation of every possible input through a sweep."""
    arithmetic()
    pairs = support.PAIRS
    cost = [
        sum((int(i <= k) - 3 * int(j <= k)) ** 2 for k in range(4)) for i, j in pairs
    ]
    swaps = []
    for k in (3, 2, 1, 0):
        p = list(range(5))
        p[k], p[k + 1] = p[k + 1], p[k]
        swaps.append([pairs.index((p[i], p[j])) for i, j in pairs])
    columns = [[(int(i == j) * support.SCALE, 0) for i in range(N)] for j in range(N)]
    out = []
    for t in range(4 * VISITS + 1):
        if t % 4 == 0:
            out.append(np.array(columns, dtype=np.int64).transpose(1, 0, 2))
        if t < 4 * VISITS:
            columns = [support.advance(v, cost, swaps[t % 4]) for v in columns]
    return np.stack(out)


def rounded(x):
    assert support.SCALE % S == 0
    ratio = support.SCALE // S
    return (x + ratio // 2) // ratio


def product(u, v):
    a, b = u[..., 0], u[..., 1]
    c, d = v[..., 0], v[..., 1]
    return (np.stack((a @ c - b @ d, a @ d + b @ c), axis=-1) + S // 2) // S


def effect(k, mask):
    adj = k.swapaxes(0, 1) * np.array([1, -1], np.int64)
    return product(adj, k * mask[:, None, None])


def coords(h):
    x = h[TRI]
    return np.concatenate((h[np.arange(N), np.arange(N), 0], x[:, 0], x[:, 1]))


def grid(site, w):
    p = masks(site)
    rows = [coords(effect(u, mask)) for u in w for mask in p]
    for first, last in TIMES:
        for one in p:
            k = product(w[last - first], w[first] * one[:, None, None])
            for two in p:
                rows.append(coords(effect(k, two)))
    a = np.stack(rows)
    assert a.shape == (M, DIMS) and np.max(abs(a)) <= S + 120
    return a


def propose(rows):
    """Supply a candidate. No tolerance on singular values enters acceptance."""
    return np.rint(B * np.linalg.pinv(rows / S)).astype(np.int64)


def certify(rows, weights):
    assert rows.shape == (M, DIMS) and weights.shape == (DIMS, M)
    assert rows.dtype == weights.dtype == np.int64
    assert -S - 120 <= rows.min() and rows.max() <= S + 120
    assert -1000 * B <= weights.min() and weights.max() <= 1000 * B
    absolute = abs(weights).sum(axis=1)
    assert int(absolute.max()) < 3500 * B
    assert 3500 * B * (S + 120) + B * S < 2**63
    # A false candidate must not be able to overflow a residual sum.
    remainder = weights @ rows - B * S * np.eye(DIMS, dtype=np.int64)
    if int(abs(remainder).max()) >= B * S:
        raise ValueError("No certified inverse")
    assert DIMS * B * S < 2**63
    raw = F(int(abs(remainder).sum(axis=1).max()), B * S)
    bound = F(int(absolute.max()), B)
    residual = raw + DIMS * bound * ERR
    if residual >= 1:
        raise ValueError("No certified inverse")
    gain = bound / (1 - residual)
    return {
        "weight_l1": str(bound),
        "grid_residual": str(raw),
        "row_error_bound": str(residual),
        "max_probability_error_gain": int(-(-gain // 1)),
    }


def path_check(fine):
    # The calibration uses a fresh copy with complete cuts read at
    # each mark. Each report leaves one basis placement.
    path = [support.PAIRS.index(q) for q in ((0, 4), (1, 0), (2, 1), (3, 2))]
    lower = F(1)
    branch = []
    for j, n in enumerate((1, 2, 1)):
        r, i = map(int, fine[n, path[j + 1], path[j]])
        prob = F(r * r + i * i, support.SCALE**2)
        # At most eight applications of the same single-column bound.
        lo = prob - F(3, 10**12)
        assert lo > 0
        lower *= lo
        branch.append(str(prob))
    assert lower > F(47541154, 10**10)
    return {"rounded_column_probabilities": branch, "probability_lower": str(lower)}


def make():
    fine = powers()
    w = rounded(fine)
    checks = {}
    for home, site in ((152, 0), (153, 4)):
        rows = grid(site, w)
        checks[str(home)] = certify(rows, propose(rows))
    return {
        "scope": "One colour class and one lower on the closed five-holder guide. The local label is read once or twice. Site and cut references, boundary, visits and channel gains are fixed.",
        "single_stops": VISITS + 1,
        "two_stop_settings": len(TIMES),
        "effects": M,
        "prior_dimension_upper": limit(11),
        "AE_BA_CB_DC": path_check(fine),
        "dimension": DIMS,
        "matrix_entry_allowance": str(ERR),
        "integer_scale": S,
        "weight_scale": B,
        "homes": checks,
    }


if __name__ == "__main__":
    print(json.dumps(make(), indent=1, allow_nan=False))
