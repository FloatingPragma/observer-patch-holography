"""Exact finite controls for REAL.md. Standard library only."""

from collections import defaultdict
from fractions import Fraction as Q
from itertools import product

# Levels r correspond to E*Delta/hbar = 2*pi*r/GRID.
# Fix beta*hbar/Delta = GRID*log(2)/(2*pi) throughout. This exceeds 1.
GRID = 4 * 3**5


def hard(n):
    h = (n - 1) // 2
    modulus = 2 * 3**h
    labels = {sign * 3**j % modulus for j in range(h) for sign in (-1, 1)}
    if n % 2 == 0:
        labels.add(modulus // 2)
    assert len(labels) == n - 1 and 0 not in labels
    return modulus, labels


def realize(mu):
    """Given exact masses at residues, check the forward Gibbs calculation."""
    assert all(w > 0 and mu[-r % GRID] == w for r, w in mu.items())
    assert sum(mu.values()) == 1
    half = GRID // 2
    levels = [0, GRID] + [a for a in mu if 0 < a <= half]
    partition = sum(Q(1, 2**j) for j in levels)
    p = {j: Q(1, 2**j) / partition for j in levels}

    # Only squares of the real off-diagonal entries are needed.
    squares = {}
    for r, w in mu.items():
        if 0 < r < half:
            den = p[r] * (p[0] - p[GRID])
            squares[0, r] = w * (p[r] - p[GRID]) / den
            squares[r, GRID] = w * (p[0] - p[r]) / den
        if r == half:
            squares[0, r] = w / (p[0] + p[r])

    actual = defaultdict(Q)
    for (a, b), x in squares.items():
        assert a < b and x > 0
        actual[(b - a) % GRID] += p[a] * x
        actual[(a - b) % GRID] += p[b] * x
    if 0 in mu:
        # The common factor u is taken out of the two diagonal entries.
        factors = {0: 1 / p[0], GRID: -1 / p[GRID]}
        u_squared = mu[0] / (1 / p[0] + 1 / p[GRID])
        assert sum(p[j] * a for j, a in factors.items()) == 0
        actual[0] += u_squared * sum(p[j] * a * a for j, a in factors.items())
    assert dict(actual) == mu
    return len(levels)


def separation(n, modulus, scale):
    """Rational checks using a lower bound scale on beta*hbar/Delta."""
    m, q = n // 2, n - 1
    gamma = scale / (modulus + scale)
    D = (modulus // 2) ** (q - 1)
    delta = min(Q(1, modulus * (m + 1)), gamma / (16 * q**2 * D))
    eps = gamma / (64 * q * D) * (delta / 4) ** (2 * q)
    assert 0 < delta * (m + 1) < Q(6, modulus)
    outside = eps * (4 / delta) ** (2 * q)
    eta = gamma / (4 * q)
    assert D * (eps + (q - 1) * delta + outside) < eta < Q(1, q)
    assert gamma * (Q(1, q) - eta) > eta
    return eps


def examples():
    # Twice the real parts at successive sixth roots. Imaginary parts
    # cancel by conjugate symmetry, including at all powers.
    twice = (2, 1, -1, -2, -1, 1)
    for n, expected in ((3, [1, Q(1, 2), Q(-1, 2)]), (4, [1, 0, 0, -1])):
        modulus, labels = hard(n)
        assert modulus == 6 and all(-j % 6 in labels for j in labels)
        c = [Q(sum(twice[j * k % 6] for j in labels), 2 * len(labels))
             for k in range(n)]
        assert c == expected
        print("n =", n, "lags", ", ".join(map(str, c)))
    # The three-node pattern i, -i, -1 instead admits a triangle.
    # Work with unnormalized Gibbs weights and absorb the common
    # partition function in all squared entries.
    j = GRID // 4
    p, r = Q(1, 2**j), Q(1, 2**(3 * j))
    x, y = 1 / (1 - p), 1 / (1 - r)
    scale = Q(1, 3) / (x + r * y)
    z = Q(1, 3) / (p + r)
    assert scale * (x + r * y) == scale * (p * x + y) == (p + r) * z == Q(1, 3)
    # Controls with only one real phase in the general construction.
    assert realize({0: Q(1)}) == 2
    assert realize({GRID // 2: Q(1)}) == 3


def check():
    examples()
    for n in range(3, 13):
        h = (n - 1) // 2
        modulus, labels = hard(n)
        assert GRID % modulus == 0
        for coeff in product(range(-2, 3), repeat=h):
            value = sum(x * 3**i for i, x in enumerate(coeff))
            assert (value % modulus == 0) == (not any(coeff))
            assert (value + modulus // 2) % modulus != 0

        eps = separation(n, modulus, Q(1))
        hard_mu = {r * (GRID // modulus): Q(1, n - 1) for r in labels}
        # Full rank control from n distinct atoms. Moving a fraction
        # eps/2 of the mass to +1 changes all lags by at most eps.
        full_mu = {r: (1 - eps / 2) * w for r, w in hard_mu.items()}
        full_mu[0] = eps / 2
        assert len(full_mu) == n
        assert realize(hard_mu) == realize(full_mu) == n // 2 + 2
        # Test nonuniform pair masses at the same positive temperature.
        varied = {r: Q(min(r, GRID - r) + 1) for r in full_mu}
        total = sum(varied.values())
        assert realize({r: w / total for r, w in varied.items()}) == n // 2 + 2
        print("n =", n, "dimension", n // 2 + 2, "modulus", modulus)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
