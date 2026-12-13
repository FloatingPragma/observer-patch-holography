"""Integer proof and later load predictions. Standalone replay, no model imports."""

from fractions import Fraction as F
import json
from pathlib import Path

BLOCK = 16
DEN = 2**16
STEPS = 8
ERR = F(1, 100_000)


def pivots(a, signed=False):
    """Positive semidefinite certificate by fraction-free Schur complements."""
    a = [row[:] for row in a]
    assert list(map(list, zip(*a))) == a
    prior = 1
    basis = []
    for i, row in enumerate(a):
        pivot = row[i]
        if pivot == 0:
            if signed or any(row[i:]):
                raise ValueError("zero diagonal with nonzero off-diagonal")
            continue
        if not signed and pivot < 0:
            raise ValueError("negative pivot")
        if pivot * prior > 0:
            basis.append(i)
        for j in range(i + 1, len(a)):
            for k in range(j, len(a)):
                z, r = divmod(pivot * a[j][k] - a[j][i] * row[k], prior)
                assert not r
                a[j][k] = a[k][j] = z
        prior = pivot
    return basis


def mul(a, b):
    cols = list(zip(*b, strict=True))
    return [
        [sum(x * y for x, y in zip(row, col, strict=True)) for col in cols] for row in a
    ]


def solve(a, b):
    """Solve for the coordinates of a sweep in a basis of measured effects."""
    n = len(a)
    rows = [list(map(F, x + y)) for x, y in zip(a, b, strict=True)]
    for k in range(n):
        row = rows[k]
        pivot = row[k]
        row = rows[k] = [x / pivot for x in row]
        for i in range(n):
            if i != k:
                f = rows[i][k]
                rows[i] = [x - f * y for x, y in zip(rows[i], row, strict=True)]
    return [row[n:] for row in rows]


def advance(row, matrix, steps):
    assert steps >= 0
    while steps:
        if steps & 1:
            row = mul([row], matrix)[0]
        steps //= 2
        if steps:
            matrix = mul(matrix, matrix)
    return row


def gram(probs):
    """Tr(P_ti P_sj) scaled by a common denominator, at complete sweeps only."""
    n = len(probs[0])

    def entry(a, b):
        if a > b:
            a, b = b, a
        t, i = divmod(a, n)
        s, j = divmod(b, n)
        return probs[s - t][i][j]

    return [[entry(i, j) for j in range(n * len(probs))] for i in range(n * len(probs))]


def centered(g, n):
    c = [
        [STEPS * (i == j) - int(i % n == j % n) for i in range(len(g))]
        for j in range(len(g))
    ]
    return mul(c, mul(g, c))


def exact_floor(g, unit, lower, rank):
    basis = pivots(g)
    assert len(basis) == rank
    h = [
        [
            lower.denominator * y - lower.numerator * unit * x
            for x, y in zip(a, b, strict=True)
        ]
        for a, b in zip(g, mul(g, g), strict=True)
    ]
    assert len(pivots(h)) == rank
    return basis


def neutral_guarantees(g, n, once):
    """Robust to entry error. Control the one nearly blind direction uniformly."""
    rank = n * n - 1
    basis = exact_floor(g, DEN, F(1454, 1000), rank)
    exact_floor(centered(g, n), DEN * STEPS**2, F(145, 100), n * (n - 1))
    delta = 24 * ERR
    assert delta / (F(145, 100) - delta) < F(13, 1000) ** 2
    for i, row in enumerate(once):
        assert row[i] * 2 <= DEN and 2 * sum(x * x for x in row) <= DEN**2
    for norm2, ratio, tv in (
        (2, 42, 425),
        (1 - 2 * ERR, 48, 301),
        (F(1, 2) - 2 * ERR - 3 * ERR**2, 57, 212),
    ):
        assert 2 * delta / norm2 < F(ratio - 26, 1000) ** 2
        assert (F(1454, 1000) - delta) * norm2 * (1 - F(ratio, 1000) ** 2) > 16 * (
            F(tv, 1000) + 2 * ERR
        ) ** 2
    return basis


def forecast(records, n):
    """Predict intermediate offsets as well, without any reflection assumption."""
    p = n - 1
    profiles = [records["profiles"][f"{n}-{i}"] for i in range(n)]
    stop = records["late_start"]
    assert records["window"] == BLOCK and stop % p == 0
    initial = [v["initial"] for v in profiles]

    def at(t, i):
        row = initial[i][t]
        assert len(row) == n and min(row) >= 0 and sum(row) == 2**t
        return [x * (DEN >> t) for x in row]

    probs = [[at(p * t, i) for i in range(n)] for t in range(STEPS + 1)]
    size = n * STEPS
    extended = gram(probs)
    g = [r[:size] for r in extended[:size]]
    centered_guarantees(probs, n, DEN)
    basis = neutral_guarantees(g, n, probs[1])
    assert pivots(extended) == basis
    base = [[g[i][j] for j in basis] for i in basis]
    M = solve(base, [[extended[i][j + n] for j in basis] for i in basis])
    # Project only onto the invariant span. No detector outside that span
    # needs to be in it. All required lags are nonnegative.
    B = []
    for a in basis:
        t, i = divmod(a, n)
        B.append(
            [v for offset in range(p) for v in at((STEPS - 1 - t) * p + offset, i)]
        )
    B = solve(base, B)
    for i, r in enumerate(profiles):
        first = [F(g[i][j], DEN) for j in basis]
        after_copy = [
            sum(F(probs[1][i][k] * g[k][j], DEN**2) for k in range(n)) for j in basis
        ]
        delay = stop // p - STEPS + 1
        free = advance(first, M, delay)
        copied = advance(after_copy, M, delay - 1)
        assert len(r["late"]) == BLOCK
        for t, block in enumerate(r["late"]):
            if t % p == 0:
                later = mul([free], M)[0]
                predicted = mul([free, copied, later], B)
                free, copied = later, mul([copied], M)[0]
            for row, observed in zip(predicted, block, strict=True):
                k = (t % p) * n
                values = row[k : k + n]
                assert sum(values) == 1 and min(values) >= 0
                assert all(
                    abs(a * records["unit"] - b) <= 1
                    for a, b in zip(values, observed, strict=True)
                )
    return len(basis)


def centered_guarantees(probs, n, unit):
    """A second certificate relying solely on the rotating directions."""
    assert len(probs) == STEPS + 1
    for table in probs:
        assert len(table) == n
        for row in table:
            assert len(row) == n and min(row) >= 0 and abs(sum(row) - unit) <= 2
    full = gram(probs)
    m = n * STEPS
    g = centered([r[:m] for r in full[:m]], n)
    # Positive inertia of (8C) G (8C) − 64*.916 I on the rounded data.
    shifted = [
        [1000 * x - 916 * unit * STEPS**2 * (i == j) for i, x in enumerate(r)]
        for j, r in enumerate(g)
    ]
    assert len(pivots(shifted, signed=True)) == n * (n - 1)
    assert F(916, 1000) - m * ERR > F(915, 1000)
    # Any one terminal holder, using only that holder's return Gram.
    for k in range(n):
        idx = range(k, m, n)
        shifted = [
            [10000 * g[a][b] - 1051 * unit * STEPS**2 * (a == b) for b in idx]
            for a in idx
        ]
        assert len(pivots(shifted, signed=True)) == n * (n - 1)
    assert F(1051, 10000) - STEPS * ERR > F(105, 1000)
    assert 2 * (2 * ERR * (2 + 3 * ERR) ** 2 + 3 * ERR * (4 + 3 * ERR)) < 41 * ERR

    # Every pair of probability mixtures on the launch sites. Check the
    # quadratic form on the basis e_i - e_last of zero-sum differences.
    def gap(i, j):
        avg = sum(full[a][b] for a in range(i, m, n) for b in range(j, m, n))
        return (1000 - 807) * (i == j) * unit * STEPS**2 - 1000 * avg

    contrast = [
        [
            gap(i, j) - gap(i, n - 1) - gap(n - 1, j) + gap(n - 1, n - 1)
            for j in range(n - 1)
        ]
        for i in range(n - 1)
    ]
    assert len(pivots(contrast)) == n - 1
    assert F(807, 1000) - n * ERR > F(806, 1000)
    assert F(806, 1000) * F(105, 1000) > STEPS * F(100, 1000) ** 2
    assert F(806, 1000) * F(915, 1000) > 16 * F(214, 1000) ** 2

    def square(v):
        return sum(
            v[i] * v[j] * full[i][j] for i in range(len(v)) for j in range(len(v))
        )

    for i in range(n):
        for j in range(n + 1):
            v = [0] * (2 * n)
            v[i] = unit
            if j < n and i != j:
                v[j] = -unit
                lo, tv, bit = 1685, 310, 148
            elif j < n:
                v[n + i] = -unit
                lo, tv, bit = 985, 237, 113
            else:
                v[n:] = [-x for x in probs[1][i]]
                lo, tv, bit = 421, 155, 74
            avg = [0] * (m + n)
            for t in range(STEPS):
                for a, x in enumerate(v):
                    avg[t * n + a] += x
            off = F(square(v) * STEPS**2 - square(avg), unit**3 * STEPS**2)
            assert off - 41 * ERR > F(lo, 1000)
            assert F(lo, 1000) * F(105, 1000) > STEPS * (F(bit, 1000) + 2 * ERR) ** 2
            assert F(lo, 1000) * F(915, 1000) > 16 * (F(tv, 1000) + 2 * ERR) ** 2


def main():
    records = json.loads(Path(__file__).with_name("islands.json").read_text())
    for n in (2, 3):
        rank = forecast(records, n)
        print(
            n,
            "holders, rank",
            rank,
            "verified. Late probabilities agree within one billionth.",
        )
    assert len(records["charged_profiles"]) == 9
    for key, trial in records["charged_profiles"].items():
        centered_guarantees(trial["initial"], int(key[0]), records["unit"])
    print("Verified all nine charged calibrations and every fixed-holder bound.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    main()
