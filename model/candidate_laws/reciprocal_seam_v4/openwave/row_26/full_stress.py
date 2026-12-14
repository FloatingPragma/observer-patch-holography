"""Integer certificates for the complete three-colour branch comparison."""

from fractions import Fraction as F
from hashlib import sha256
from itertools import product
import json
from math import isqrt
from pathlib import Path
from sympy import Matrix

OUT = Path(__file__).with_suffix(".json")
SOURCE = OUT.with_name("full_branches.json")
S = 10**9
N = 100
MID = (10, 8, 8, 1)


def interval(x):
    return max(0, x - 1), min(S, x + 1)


def determinant(data):
    table = [a + [b[0]] for a, b in zip(data["B"], data["xy"], strict=True)]
    indices = [
        next(i for i, q in enumerate(data["Q"]) if abs(q - x) < 1000)
        for x in (761020744, 0, 308034949, 559922293, 758514120)
    ]
    det = F(abs(int(Matrix([table[i] for i in indices]).det())), S**5)
    # Five factors, each between zero and one, and 5! products.
    assert det - F(600, S) > F(24, 100)
    return indices


def multiplier(j):
    r = isqrt(S * S // 7)
    assert 7 * r * r < S * S < 7 * (r + 1) ** 2
    return (
        ((S - r - 1) // 2, (S - r + 1) // 2)
        if j == 1
        else ((S + r) // 2, (S + r + 2) // 2)
    )


def columns(data):
    cols = [[] for _ in MID]
    for i, (r, row, q) in enumerate(
        zip(data["ranks"], data["B"], data["Q"], strict=True)
    ):
        for j, g in enumerate(row):
            # Exact zeros by the colour representation, not a threshold on g.
            if (i < 10 and j == 3) or (r == 21 and j != 0):
                assert g == 0
                continue
            g0, g1 = interval(g)
            cols[j].append((*interval(q), r * g0, r * g1))
    return cols


def terms(cols, j):
    """Each row bounds 3−E in units 1/S and coefficient up to common scale."""
    u, v = multiplier(j)
    for a, b, c in product(cols[0], cols[j], cols[3]):
        low = (S - v) * a[0] - S * b[1] + u * c[0]
        high = (S - u) * a[1] - S * b[0] + v * c[1]
        g, h = a[2] * b[2] * c[2], a[3] * b[3] * c[3]
        yield (
            3 * S - a[1] - b[1] - c[1],
            3 * S - a[0] - b[0] - c[0],
            low * (g if low > 0 else h),
            high * (h if high > 0 else g),
        )


def derivative(cols, j):
    rows = sorted(terms(cols, j), reverse=True)
    assert rows[0][0] > max(r[1] for r in rows[1:]) >= 0
    signs = []
    for n in range(N + 1):
        lo = sum(a for _, _, a, _ in rows)
        hi = sum(b for _, _, _, b in rows)
        assert lo > 0 or hi < 0
        signs.append(1 if lo > 0 else -1)
        if n < N:
            rows = [
                (
                    u,
                    v,
                    a * (u if a >= 0 else v) // (3 * S),
                    -((-b) * (v if b >= 0 else u) // (3 * S)),
                )
                for u, v, a, b in rows
            ]
    # Even dropping every friendly term except the slowest one suffices.
    if signs[-1] > 0:
        leader = rows[0][2]
        opposed = sum(max(-a, 0) for _, _, a, _ in rows[1:])
    else:
        leader = -rows[0][3]
        opposed = sum(max(b, 0) for _, _, _, b in rows[1:])
    assert leader > opposed > 0
    changes = [n for n in range(1, N + 1) if signs[n] != signs[n - 1]]
    assert len(changes) == 1
    return dict(
        initial=signs[0],
        first_change=changes[0],
        tail_from=N,
        leader_over_opposed_milli=1000 * leader // opposed,
    )


def series(t, n):
    out = F(1)
    for i in range(n, 0, -1):
        out = 1 - t * out / i
    return out


def point(cols):
    results = []
    for col, d in zip(cols, MID, strict=True):
        lo = sum(a * series(F(6 * v, S), 35) for u, v, a, b in col) / (S * 9 * d)
        hi = sum(b * series(F(6 * u, S), 34) for u, v, a, b in col) / (S * 9 * d)
        results.append([int(lo * S // 1), int(-(-hi * S // 1))])
    (a, b), (_, low), (_, h), (alt, alt2) = results
    assert 1000 * alt > 67 * b and alt2 < a
    for j, x, y, k in [(1, low, 421, 312), (2, h, 154, 689)]:
        assert 1000 * x < y * a and multiplier(j)[1] <= S * k // 1000
        assert F(y, 1000) ** 1000 < F(67, 1000) ** k
    return results


def read():
    raw = SOURCE.read_bytes()
    data = json.loads(raw)
    assert data["scale"] == S and data["error_units"] == 1
    assert sum(data["ranks"]) == 243 and len(data["ranks"]) == 21
    cols = columns(data)
    return dict(
        branch_sha256=sha256(raw).hexdigest(),
        minor_rows=determinant(data),
        Z_at_six=point(cols),
        scale=S,
        low=derivative(cols, 1),
        high=derivative(cols, 2),
    )


if __name__ == "__main__":
    print(json.dumps(read(), indent=2))
