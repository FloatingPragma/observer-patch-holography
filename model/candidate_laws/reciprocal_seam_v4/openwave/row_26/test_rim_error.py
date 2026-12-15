"""Exact extremizing perturbations for the two positive rim averages."""

from fractions import Fraction as F

U, L, C = F(1, 4), F(1, 4), F(25, 9)
LO, HI = F(1, 3), F(2, 3)
A = F(81, 2) * C * (U / L + HI)


def integrate(f, left, right):
    # Closed nine-point quadrature on one polynomial piece in x.
    weights = (989, 5888, -928, 10496, -4540, 10496, -928, 5888, 989)
    h = right - left
    return h * sum(w * f(left + i * h / 8) for i, w in enumerate(weights)) / 28350


def test_exact_rule_and_normalizations():
    for n in range(10):
        assert integrate(lambda x: x**n, LO, HI) == (HI ** (n + 1) - LO ** (n + 1)) / (
            n + 1
        )
    for f in (lambda x: 6 * x * (1 - x), lambda x: 12 * x * (1 - x) ** 2):
        assert integrate(f, F(0), F(1)) == 1
    assert A == F(375, 2)


def packet(start, eps, pressure):
    """One monotone step saturating the boost, or a positive pressure pulse."""

    def values(x):
        z = max(F(0), min(F(1), (x - start) / eps))
        bump = 30 * z * z * (1 - z) ** 2 / (eps * L)
        m = 0 if pressure else z**3 * (10 - 15 * z + 6 * z * z)
        r = U + L * x
        d = m + C * r * bump * (1 if pressure else -1)
        w = 6 * x * (1 - x) / L
        blend = L * x * (1 - x) / (4 * C * r)
        return m, d, L * 2 * (1 - x) * w * m, L * w * (m + blend * (d - m))

    grid = sorted({F(0), LO, HI, F(1), start, start + eps})

    def total(index, left=F(0), right=F(1)):
        return sum(
            integrate(lambda x: values(x)[index], a, b)
            for a, b in zip(grid, grid[1:])
            if left <= a < b <= right
        )

    m1 = total(2)
    gap = total(3) - m1
    # Direct moments versus the nonnegative budget on the single bump.
    assert gap == integrate(
        lambda x: F(3, 2)
        * x**2
        * (1 - x) ** 2
        * 30
        * (x - start) ** 2
        * (start + eps - x) ** 2
        / eps**5,
        start,
        start + eps,
    )
    return [
        (s - m1) / gap
        for s in (
            values(LO)[0],
            values(HI)[0],
            3 * total(1, LO, HI),
            values(F(1, 2))[1],
        )
    ]


def test_four_sharp_constants():
    eps = F(1, 10**8)
    low = packet(LO, eps, False)
    high = packet(HI - eps, eps, False)
    spike = packet(HI - eps, eps, True)
    for mleft, mright, mean, _ in (low, high, spike):
        assert -8 <= mleft <= mright <= 12
        assert -189 <= mean <= A
    assert 0 < low[0] + 8 < F(1, 100000)
    assert 0 < 12 - high[1] < F(1, 100000)
    assert 0 < high[2] + 189 < F(1, 10000)
    assert 0 < A - spike[2] < F(1, 10000)


def test_no_pointwise_release_bound():
    def peak(eps):
        return packet((1 - eps) / 2, eps, True)[3]

    assert peak(F(1, 1000)) > 9 * peak(F(1, 100)) > 10000
