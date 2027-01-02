"""Two releases from local gradients and clock comparison. See TWO_FALLS.md."""

from fractions import Fraction as Q
from itertools import product
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent


def premises():
    """Use both priorities and the complete signed comparison at 23."""
    t = run_path(str(HERE / "triads.py"))
    trials = 0
    for config, opening, *cases in t["W"]["R"]["read"](
        HERE / "warning.json.gz", t["W"]["DIGEST"]
    ):
        rev = config[0]
        for menu, words, raw in cases:
            a, n, b, other = menu
            if (a, b) != (21, 38) or n != other or n < 40:
                continue
            r = t["Replay"](opening, rev, *menu).finish()
            assert r.report() == (words, raw)
            edges, _ = t["advances"](r)
            q, _ = t["paths"](r, edges, (rev, a, b), n)
            assert q == 3
            assert t["PATHS"][rev, a, b][2:] == (
                (2, 10, 10, 4),
                (5, 17, 20, 7),
                (33, 38),
            )
            assert t["posts"](r)[17:21] == [33, 35, 37, 38]
            assert len({bytes(r.words[23][i - 2 : i]) for i in range(33, 39)}) == 6
            trials += 1
    assert trials == 6
    assert Q(6**2, 7) > Q(5**2, 6)
    return trials


def parameters(r, g):
    """Inputs are ratios. Use h1 as the unit of inverse length."""
    assert r > 1 and 0 < g < r
    return 2 / (r * (r + 1)), (1 - g * g) / (r * r - 1)


def minimum(r, g, budget):
    c, d = parameters(r, g)
    if budget * (2 + c) >= 1:
        return None
    return budget * (1 + d) / (1 - budget * (2 + c))


def exterior(r, g, m):
    """Reconstruct a vacuum band, then take both readings from the metric."""
    c, d = parameters(r, g)
    lam = c * m + d
    inv = 1 + 2 * m + lam
    assert inv > 0
    # F² at R1 and R2. The common length standard has h1=1.
    f1 = 1 - (2 * m + lam) / inv
    f2 = 1 - (2 * m / r + lam * r**2) / inv
    assert f1 > 0 and f2 == g * g * f1
    h2 = g / r
    assert f1 * inv == 1 and f2 * inv / r**2 == h2**2
    # Compare inward initial acceleration in local radar distance.
    first = m - lam
    second = (m / r**3 - lam) / h2
    ratio = (2 * r + 1) / (r * r * (r + 2))
    assert ratio == (c - 1 / r**3) / (1 - c) > 0
    assert second * h2 == -ratio * first - (1 + ratio) * d
    assert first - second * h2 == (1 - 1 / r**3) * m
    # Translate the same width and its conjugate energy to station two.
    width = Q(23, 7)
    cost = Q(25, 6)
    limit = cost / width
    assert limit / g == cost / (width * g)
    assert (m / inv) / limit == (m / (g * inv)) / (cost / (width * g))
    return first, second, m / inv


def interval():
    # Directed bounds valid simultaneously on the entire rectangle.
    r0, r1 = Q(199, 100), Q(201, 100)
    g0, g1 = Q(99, 100), Q(101, 100)
    assert r0 > g1
    assert 2 / (r1 * (r1 + 1)) > Q(330, 1000)
    assert 2 / (r0 * (r0 + 1)) < Q(337, 1000)
    assert 1 / r0**3 < Q(127, 1000)
    assert max(1 - g0 * g0, g1 * g1 - 1) / (r0 * r0 - 1) < Q(7, 1000)
    lower = Q(1, 20) * Q(993, 1000) / (1 - Q(233, 100) * Q(1, 20))
    assert lower > Q(56, 1000)
    assert Q(663, 1000) * lower - Q(7, 1000) > Q(3, 100)
    assert (Q(203, 1000) * lower - Q(7, 1000)) * r0 / g1 > Q(1, 125)
    for r, g in product((r0, r1, Q(2)), (g0, g1, Q(1))):
        c, d = parameters(r, g)
        assert minimum(r, g, 1 / (2 + c)) is None
        for b in (Q(1, 20), Q(1, 4)):
            m = minimum(r, g, b)
            for mult in (Q(1, 2), Q(1), Q(2)):
                a1, a2, capacity = exterior(r, g, m * mult)
                assert (capacity >= b) == (mult >= 1)
                assert capacity < 1 / (2 + c)
                if mult >= 1:
                    assert a1 > Q(3, 100) and a2 < -Q(1, 125)


def check():
    count = premises()
    interval()
    r, g = Q(2), Q(1)
    for m in (Q(1, 16), Q(1, 8)):
        first, second, capacity = exterior(r, g, m)
        assert first > 0 and second == -Q(5, 8) * first
        assert capacity >= Q(1, 20)
    assert exterior(r, g, Q(1, 16)) == (Q(1, 24), -Q(5, 192), Q(3, 55))
    assert exterior(r, g, Q(0)) == (0, 0, 0)
    a1, a2, capacity = exterior(r, Q(99, 100), Q(1, 200))
    assert a1 < 0 and a2 < 0 and capacity < Q(1, 20)
    # Minimum spread at r=2 gives the strict factor four on the gap.
    assert Q(36, 7) * Q(7, 3) / 3 == 4
    print(
        f"{count} native comparisons at 23. The two-release bounds, error interval and failed coverage controls passed."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
