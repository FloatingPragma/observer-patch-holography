"""Exact relay tests. Run with python3 -IBS bilocal.py."""

from fractions import Fraction as F
from itertools import product

BITS = (0, 1)
SIGNS = (-1, 1)
CELLS = tuple(product(BITS, repeat=2))
ZERO = dict.fromkeys(CELLS, F(0))


def phase(t, x):
    return (-1) ** (t * x)


def table(rows):
    """Generate the unbiased table from (outcome mass, Fourier coefficients)."""
    data = {}
    for b, (mass, h) in rows.items():
        for x, z in CELLS:
            corr = sum(h[t, u] * phase(t, x) * phase(u, z) for t, u in CELLS)
            for a, c in product(SIGNS, repeat=2):
                data[x, z, a, b, c] = (mass + a * c * corr) / 4
    assert min(data.values()) >= 0
    assert sum(mass for mass, _ in rows.values()) == 1
    return data


def load(rows):
    return {tu: sum(abs(h[tu]) for _, h in rows.values()) for tu in CELLS}


def opposing_ok(a, b):
    """sqrt(a) + sqrt(b) <= 1, for a,b nonnegative."""
    return a + b <= 1 and 4 * a * b <= (1 - a - b) ** 2


def fits(m):
    """Is there a product distribution dominating the four entries?"""
    cuts = {F(0), F(1)}
    for u in BITS:
        total = m[0, u] + m[1, u]
        if total:
            cuts.add(F(m[0, u], total))
    cuts = sorted(cuts)
    for p in cuts:
        weights = (p, 1 - p)
        if any(m[t, u] and not weights[t] for t, u in CELLS):
            continue
        if (
            sum(max(m[t, u] / weights[t] for t in BITS if weights[t]) for u in BITS)
            <= 1
        ):
            return True
    for lo, hi in zip(cuts, cuts[1:]):
        mid = (lo + hi) / 2
        a = b = F(0)
        for u in BITS:
            if m[0, u] * (1 - mid) >= m[1, u] * mid:
                a += m[0, u]
            else:
                b += m[1, u]
        if a * (1 - lo) ** 2 >= b * lo**2 and a * (1 - hi) ** 2 <= b * hi**2:
            if opposing_ok(a, b):
                return True
    return False


def bilocal(rows):
    return (
        all(sum(h[tu] for _, h in rows.values()) == 0 for tu in CELLS)
        and all(sum(map(abs, h.values())) <= m for m, h in rows.values())
        and fits(load(rows))
    )


def verify_model(rows, p, q):
    """Build the relay kernel and compare each predicted entry with the table."""
    expected = table(rows)
    left, right = (p, 1 - p), (q, 1 - q)
    capacity = {(t, u): left[t] * right[u] for t, u in CELLS}
    slack = {tu: capacity[tu] - v for tu, v in load(rows).items()}
    free = sum(slack.values())
    assert min(slack.values()) >= 0
    observed = dict.fromkeys(expected, F(0))
    for (t, u), weight in capacity.items():
        if not weight:
            continue
        for r, s in product(SIGNS, repeat=2):
            total = F(0)
            for b, (mass, h) in rows.items():
                residual = mass - sum(map(abs, h.values()))
                extra = residual * slack[t, u] / free if free else 0
                prob = (abs(h[t, u]) + extra + r * s * h[t, u]) / weight
                assert 0 <= prob <= 1
                total += prob
                for x, z in CELLS:
                    a, c = r * phase(t, x), s * phase(u, z)
                    observed[x, z, a, b, c] += weight * prob / 4
            assert total == 1
    assert observed == expected


def ideal(eta):
    rows = {"miss": (1 - eta, ZERO)}
    for b, d in product(SIGNS, repeat=2):
        rows[b, d] = (eta / 4, ZERO | {(0, 0): b * eta / 8, (1, 1): d * eta / 8})
    return rows


def asymmetric(eta):
    rows = {"miss": (1 - eta, ZERO)}
    for t, b in product(BITS, SIGNS):
        mass = eta * (12 if t == 0 else 1) / 26
        h = ZERO.copy()
        # Compute the two-qubit expectation by the X,Z dot product.
        for u in BITS:
            for z in BITS:
                cx, cz = F(3, 5) * phase(1, z), F(4, 5)
                value = F(3, 5) * cx + F(4, 5) * cz if t == 0 else cx
                h[t, u] += mass * b * phase(u, z) * value / 2
        rows[t, b] = mass, h
    return rows


def main():
    half = F(1, 2)
    verify_model(ideal(half), half, half)
    assert bilocal(ideal(half)) and not bilocal(ideal(F(501, 1000)))
    for eta in (F(0), F(3, 4), F(39, 41), F(39, 40), F(1)):
        rows = asymmetric(eta)
        table(rows)
        m = load(rows)
        assert list(m.values()) == [eta * v / 325 for v in (192, 108, 0, 15)]
        assert opposing_ok(m[0, 0], m[1, 1]) and opposing_ok(m[0, 1], m[1, 0])
        assert bilocal(rows) == (eta <= F(39, 41))
        if bilocal(rows):
            verify_model(rows, F(36, 41), F(16, 25))
    # The one-sided finite-sample control and an interior optimum.
    assert not fits(
        {cell: max(0, v - F(1, 200)) for cell, v in load(asymmetric(F(39, 40))).items()}
    )
    assert fits(ZERO | {(0, 0): F(1, 9), (1, 1): F(4, 9)})
    assert fits(ZERO | {(1, 0): F(1)})
    # A normalized table can fail the per-outcome condition alone.
    h = {(t, u): F((-1) ** (t * u), 16) for t, u in CELLS}
    bad = {1: (F(1, 8), h), -1: (F(7, 8), {k: -v for k, v in h.items()})}
    table(bad)
    assert fits(load(bad)) and not bilocal(bad)
    print("Relay thresholds verified: ideal 1/2, asymmetric 39/41")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
