"""Lattice decoding, seven clock predictions and a colliding direction."""

from fractions import Fraction
from itertools import product

from . import strip as s


def test_integral_strip_and_receivers():
    central, glue, four, _ = s.records()
    assert sorted(s.exceptions(glue, four).values()) == [-5, -4, -3, 0, 0, 2]
    assert glue["patterns"] == [1, 2, 152773434, 3]
    # The exceptional pattern-2 B-minus anchor has difference -2.
    assert glue["anchors"][5][2:] == [3723, 3725]
    for r, x in central["report"]:
        out = s.recover(s.project(x))
        assert out == tuple(x)
        assert [
            max(abs(v - w) for v, w in zip(out, a, strict=True))
            for a in glue["anchors"]
        ] == r["versions"]
    for a in glue["anchors"]:
        assert s.recover(s.project(a)) == tuple(a)
    for a, b, c, gap in product(range(-2, 3), range(-2, 3), range(-2, 3), range(-5, 3)):
        x = (a, b, c, c - gap)
        assert s.recover(s.project(x)) == x
    # The endpoints of a strip made one integer wider can coincide.
    assert s.project((0, 0, 0, 5)) == s.project((9, 0, 9, 6))


def test_coordinate_precision_is_sharp_on_the_whole_strip():
    a, b = (0, 0, 0, 0), (1, 0, 1, 0)
    mid = (0, Fraction(-1, 36), Fraction(1, 36))
    for x in (a, b):
        z = tuple(Fraction(v, 18) for v in s.project(x))
        assert max(abs(u - v) for u, v in zip(z, mid, strict=True)) == Fraction(1, 36)
        near = [v + (u - v) / 1000 for u, v in zip(z, mid, strict=True)]
        assert s.recover([round(18 * v) for v in near]) == x


def test_all_21_intervals_from_the_registered_graph():
    _, _, _, links = s.records()
    lengths = {(a, b): (0 if a == b else 100) for a, b in product(s.SITES, repeat=2)}
    for row in links:
        a, b = row["owners"]
        if (a, b) in lengths and row["kind"] != "abstain":
            lengths[a, b] = lengths[b, a] = 1
    for c, a, b in product(s.SITES, repeat=3):
        lengths[a, b] = min(lengths[a, b], lengths[a, c] + lengths[c, b])
    report = s.report()
    assert report["coordinates_times_18"][s.LEAF] == (0, -2, -16)
    assert len(report["pairs"]) == 21
    assert all(lengths[a, b] == d for a, b, d in report["pairs"])


def test_equidistant_leaf_alone_does_not_ensure_reversibility():
    central, _, _, _ = s.records()
    by_key = {r["key"]: (x, r["versions"]) for r, x in central["report"]}

    def simpler(x):
        a, b, c, d = x
        return (
            a - c,
            c + d - 2 * (a - b),
            a - d,
        )  # twice the coordinates along (1,0,1,1)

    z = {k: simpler(by_key[k][0]) for k in s.SITES}
    assert all(s.distance(z[a], z[b]) == 2 * d for a, b, d in s.report()["pairs"])
    left, t = by_key[s.CYCLE[0]]
    right, u = by_key[1597151107]
    assert simpler(left) == simpler(right) and t[1] == u[1] == 1
    assert t[0] == 0 and u[0] == 2
    assert s.project(left) != s.project(right)
