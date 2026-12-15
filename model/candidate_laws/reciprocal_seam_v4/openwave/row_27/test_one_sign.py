"""Compare the two routes with every six-letter permutation in the path sum."""

from collections import defaultdict
from fractions import Fraction

from flint import acb, arb, ctx, fmpz_mat

from ..row_26 import nested_screen as n
from ..row_26 import probe_paths
from .one_sign import coefficients

ID = (0, 1, 2, 3, 4, 5)  # H G I F B A
X = (0, 1, 2, 4, 3, 5)
Y = (0, 1, 2, 3, 5, 4)
YX = (0, 1, 2, 4, 5, 3)
XY = (0, 1, 2, 5, 3, 4)


def test_effect_before_and_at_eight():
    with ctx.workprec(144):
        p_i, c, d, g = coefficients()
        full = {
            ID: c + g / 2,
            X: d,
            Y: d,
            YX: acb(-g / 4, d / 2),
            XY: acb(-g / 4, -d / 2),
        }
        for mark, state in zip(range(1, 9), probe_paths.walks()):
            positive = defaultdict(acb)
            for mask, terms in probe_paths.effects(state):
                if "I" in mask and "H" not in mask:
                    for key, term in terms.items():
                        positive[key] += term
            expected = full if mark == 8 else {ID: p_i if mark >= 5 else 0}
            for key in positive.keys() | expected.keys():
                residual = positive[key] - expected.get(key, 0)
                assert residual.contains(0) and abs(residual) < arb("1e-33")


def test_every_cosine_and_first_sine():
    def tr(a):
        return sum(int(a[j, j]) for j in range(42))

    x, y, h = (fmpz_mat(n.swap(e).tolist()) for e in ("BF", "BA", "FA"))
    plus, minus = y * x + x * y, y * x - x * y
    assert tr(x) == tr(y) == tr(h) == tr(minus) == 0
    a, b = (fmpz_mat(v.tolist()) for v in n.sweep())
    u, v = a, b
    # u+i v = 16^k F^k. Re tr(F^k H) = tr(cos(k phase) H) for H Hermitian.
    for k in range(1, 43):
        assert tr(u * x) == tr(u * y) == tr(u * h) == tr(v * minus) == 0
        assert tr(v) == tr(v * plus) == 0
        if k == 1:
            assert Fraction(tr(v * (x + y)), 42 * 16) == Fraction(31, 168)
            assert Fraction(-tr(u * minus), 2 * 42 * 16) == -Fraction(11, 192)
            switch = Fraction(
                2 * tr(u) * int(tr(y * x)) - 42 * tr(u * plus), 4 * 42**2 * 16
            )
            assert switch == Fraction(701, 18816)
        u, v = u * a - v * b, v * a + u * b


def test_positive_gain():
    with ctx.workprec(144):
        p_i, c, d, g = coefficients()
        assert arb(".09377970195999") < p_i < arb(".09377970196000")
        assert (
            arb(".09014184838606") < c + d * 2 / 3 + g * 4 / 9 < arb(".09014184838607")
        )
        assert arb("400.30121538548") < 1 / g < arb("400.30121538549")
        assert arb("-.000570491560") < d < arb("-.000570491559")
        assert arb(".002498118820") < g < arb(".002498118821")
        assert arb(".00002326") < g * 701 / 18816 / 4 < arb(".00002327")


def test_outside_the_calibration():
    with ctx.workprec(144):
        _, c, d, g = coefficients()
        # Equal mixture of symmetric and alternating has zero pair means.
        # A cycle eigenstate has zero pair means as well.
        balanced = c + g * 3 / 8
        chiral = c + g * 3 / 4 - d * arb(3).sqrt() / 2
        r = (balanced - c) / (chiral - c)
        assert 0 < r < 1 and (c + r * (chiral - c)).overlaps(balanced)
        assert r * 3 / 4 < arb(".30")
        # With both cycle means real, varying the pairs can mimic the same hit.
        assert c + 2 * d < balanced < c - 2 * d
