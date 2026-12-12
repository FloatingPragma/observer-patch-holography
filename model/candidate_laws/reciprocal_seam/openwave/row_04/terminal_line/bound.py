"""Certified operator inequality for the bounded terminal score (integer arithmetic)."""

from fractions import Fraction as Q
from math import factorial, isqrt
import numpy as np

LOW = 40
CUT = 192
S = 10**14
SIDE = [87284, 84445, 94260, 97037, 92400]
WEIGHTS = SIDE + [10**6 - 2 * sum(SIDE)] + SIDE[::-1]
STEP = 5
MAX = Q(736, 1000)
HIGH = Q(28, 100)
COMP = Q(36, 100)
LEAK = Q(41, 10000)
TARGET = Q(530331, 10**6)


def lower_root(x, scale=S):
    return isqrt(x.numerator * scale**2 // x.denominator)


def upper_root(x):
    return Q(lower_root(x) + 1, S)


def entry(n, m):
    """F_nm rounded towards zero in units 1/S."""
    if (n + m) % 2:
        return 0
    half = (n + m) // 2
    coef = (
        (-1) ** (m + half)
        * Q(factorial(2 * half), 4**half * factorial(half))
        * Q(4 * half - 1 - (m - n) ** 2, 2 * (2 * half - 1))
    )
    root = lower_root(coef**2 / (2 * factorial(n) * factorial(m)))
    return root if coef >= 0 else -root


def powers(n):
    """R^5k components truncated towards zero in units 1/S."""
    x, y, d = 1, 0, 1
    out = []
    for _ in range(n):
        a = abs(x) * S // d
        b = isqrt(203 * y * y * S * S) // d
        out.append((a if x >= 0 else -a, b if y >= 0 else -b))
        for _ in range(STEP):
            x, y, d = 11 * x + 203 * y, 11 * y - x, 18 * d
    return out


def certify():
    assert (LOW, CUT, STEP) == (40, 192, 5)
    assert min(WEIGHTS) > 0 and sum(WEIGHTS) == 10**6
    assert TARGET**2 > Q(9, 32)
    F = np.array([[entry(n, m) for m in range(CUT)] for n in range(LOW)], object)
    # Each same-parity series falls in squared size by at least half here.
    tail = 2 * sum(
        Q(abs(entry(n, m)) + 1, S) ** 2 for n in range(LOW) for m in [CUT, CUT + 1]
    )
    assert tail < Q(1, 10**19)
    w = [Q(x, 10**6) for x in WEIGHTS]
    r = powers(CUT * (len(w) - 1) + 1)
    off = Q()
    bounds = []
    for j in range(1, len(w)):
        # Lower bound on the sum of squares of the true projected product.
        # In each component, the rounded triple products lose <= 3/S per term.
        # A common unit phase on each output column cancels in the norm.
        kept = 0
        for axis in (0, 1):
            vec = np.array([r[j * n][axis] for n in range(CUT)], object)
            approx = (F * vec) @ F.T
            error = 3 * CUT * S**2 + S**3 // 10**19
            kept += sum(max(0, abs(x) - error) ** 2 for x in approx.flat)
        total = Q(9 * S, 64 * abs(r[j][1]))
        remainder = total - Q(kept, S**6)
        assert remainder > 0
        bound = upper_root(remainder)
        off += 2 * bound * sum(a * b for a, b in zip(w, w[j:]))
        bounds.append(str(bound))
    diag = MAX * max(w)
    assert HIGH**2 > diag * HIGH + off

    scales = []
    for k in range(CUT):
        parts = [
            sum(WEIGHTS[j] * r[j * k][axis] for j in range(len(w))) for axis in [0, 1]
        ]
        scales.append(isqrt(sum(x * x for x in parts)) // 10**6 + 3)
    M = np.array(
        [
            [(abs(F[n, m]) + 1) * scales[abs(m - n)] for m in range(CUT)]
            for n in range(LOW)
        ],
        object,
    )
    assert Q(sum(x * x for i, x in enumerate(M[1]) if i != 1), S**4) + tail < LEAK**2
    idx = [i for i in range(LOW) if i != 1]
    left = M[idx][:, idx]
    right = M[idx][:, LOW:]
    mix = right @ right.T
    rows = [
        Q(sum(a), S**2) + (Q(sum(b), S**4) + tail) / (COMP - HIGH)
        for a, b in zip(left, mix)
    ]
    assert max(rows) < COMP
    return dict(
        low=LOW,
        columns=CUT,
        weights=WEIGHTS,
        stride=STEP,
        tail=str(tail),
        pairs=bounds,
        high=str(HIGH),
        complement=str(COMP),
        leak=str(LEAK),
        target=str(TARGET),
        row_bound=str(max(rows)),
    )
