"""Exact arithmetic for PARITY.md. Run python3 -IBS parity.py."""

from fractions import Fraction as F
from itertools import combinations, product
from pathlib import Path
from runpy import run_path

STAR = run_path(str(Path(__file__).with_name("star.py")))
WORDS = STAR["words"](3)


def constants():
    # log y > 2(z + z^3/3 + ...), z=(y-1)/(y+1)>0, truncated.
    lower_log2 = 2 * (F(1, 3) + F(1, 81))
    assert 3 * lower_log2 + 7 * F(2, 15) > 3
    assert 1 + F(1, 3) + F(1, 18) + F(1, 162) > F(25, 18)
    # (3/2-4p)^2 - (2-18p) has all positive coefficients.
    assert F(9, 4) - 2 > 0 and 18 - 12 > 0
    assert F(1, 4) - F(1, 6) - F(1, 32) > 0
    assert F(1, 20) + F(19, 20) * F(22, 57) == F(5, 12)


def pauli(t, index):
    """Apply the X/Z word t to a computational basis label."""
    return tuple(v ^ (1 - s) for s, v in zip(t, index, strict=True)), STAR["chi"](
        t, index
    )


def opposite():
    # Each source is a maximally entangled pair with settings (X+Z)/sqrt(2),
    # (X-Z)/sqrt(2). The relay measures (S_t+S_u)/sqrt(2).
    matrices = {}
    for t in WORDS:
        matrices[t] = [pauli(t, index) for index in WORDS]
    for t, u in product(WORDS, repeat=2):
        inner = sum(
            a * b
            for (i, a), (j, b) in zip(matrices[t], matrices[u], strict=True)
            if i == j
        )
        assert inner == 8 * int(t == u)
    trials = 0
    for t, u in combinations(WORDS, 2):
        if (sum(t) + sum(u)) % 2 == 0:
            continue
        for v in WORDS:
            i, a = pauli(t, v)
            j, b = pauli(u, v)
            k, c = pauli(u, i)
            ell, d = pauli(t, j)
            assert k == ell and a * c == -b * d
        # Tr(B_b S_v)/(8 sqrt(8)) = b/8 for v=t,u and zero otherwise.
        rate = F(1, 8)
        q = F(1, 8)
        assert 2 * (2 * rate) ** 2 / q == 1
        trials += 1
    assert trials == 16
    print(
        trials,
        "opposite-parity pairs saturate the ellipse in separate quantum examples",
    )


def collision():
    # All distributions on eight words in eighths, keeping the even-majority half.
    rows = 0
    for cuts in combinations(range(15), 7):
        counts = [j - i - 1 for i, j in zip((-1, *cuts), (*cuts, 15), strict=True)]
        assert sum(counts) == 8
        fourier = [
            sum(c * STAR["chi"](t, x) for c, x in zip(counts, WORDS, strict=True))
            for t in WORDS
        ]
        if fourier[7] < 0:
            continue
        odd = (8 - fourier[7]) // 2
        assert sum(c * c for c in fourier) == 8 * sum(c * c for c in counts)
        for pos in (1, 2, 4):
            assert abs(fourier[pos] - fourier[7 - pos]) <= 2 * odd
        rows += 1
    print(
        rows,
        "even-majority distributions checked for Parseval and the three pair bounds",
    )


def labels(support, size):
    mass = {1: F(1, 2), -1: F(1, 2)}
    coefficients = {
        b: {t: b * size * int(t in support) / 2 for t in WORDS} for b in mass
    }
    assert STAR["per_label"](mass, coefficients)
    table = STAR["unbiased"](3, mass, coefficients)
    assert STAR["full"](3, table, mass) == (mass, coefficients)
    return mass, coefficients


def single_parity():
    """Check the three pair partitions for each parity on a rational grid."""
    for parity in (0, 1):
        support = [t for t in WORDS if sum(t) % 2 == parity]
        for a, b, v, d in product(range(1, 7), range(1, 7), range(1, 7), range(7)):
            total = a + b + v + d
            masses = (a, b, v, d)
            actual = [
                sum(w * t[i] for t, w in zip(support, masses, strict=True))
                for i in range(3)
            ]
            pairs = [a + b, a + v, a + d]

            def reflect(rows):
                return sorted(min(z, total - z) for z in rows)

            assert reflect(actual) == reflect(pairs)
            assert a * (b + v) * (b + d) - b * (a + v) * (a + d) == (a - b) * (
                v * d - a * b
            )
    # exp(3 H_2(1/3) - log 3) = 9/4.
    assert F(3**3, 2**2) / 3 == F(9, 4)
    print("Single-parity marginal partitions and stationary-point identity checked")


def controls():
    # The first control involves sqrt(8). Test its squared ellipse and capacity.
    squared = F(1, 8)
    assert 2 * squared / F(1, 8) == 2
    assert F(1, 4) ** 3 / squared == F(1, 8)
    # The second control reaches the limitation of the two numerical bounds.
    support = [t for t in WORDS if sum(t) == 2]
    mass, h = labels(support, F(1, 3))
    q = [(F(1, 3), F(2, 3))] * 3
    eta = F(4, 9)
    L, M = STAR["loads"](h, 3)
    assert not any(M.values())
    for t in WORDS:
        capacity = STAR["tensor"](q, t)
        assert L[t] ** 2 <= capacity * int(sum(t) % 2 == 0)
        if t in support:
            assert eta * L[t] == capacity == F(4, 27)
    # 4/27 - x(1-x)^2 = (4/3-x)(x-1/3)^2 on [0,1].
    for x in map(F, range(4)):
        assert F(4, 27) - x * (1 - x) ** 2 == (F(4, 3) - x) * (x - F(1, 3)) ** 2
    data = STAR["lossy"](3, mass, h, eta)
    model = STAR["model"](3, *data, q)
    assert STAR["same"](STAR["observe"](3, model), STAR["unbiased"](3, *data))
    print(
        "Three even words give an exact classical model at 4/9 and exclude every higher rate"
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    constants()
    opposite()
    collision()
    single_parity()
    controls()
