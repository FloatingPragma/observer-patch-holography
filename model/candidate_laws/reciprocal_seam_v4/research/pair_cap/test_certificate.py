"""Exact preparation controls against the released pair comparison."""

from sympy.polys.domains import QQ

from ..pair_band.projection import PACKET, SEVEN, weight
from .certificate import certificate
from .launch import CHOICE, WORDS, comparison, majority, permutations, survey, visit


def test_cap():
    for parity in (0, 1):
        assert certificate(parity)
    # The reference-assisted preparation does break a conserved comparison.
    assert sum(PACKET.values()) == 0 and weight("packet") > QQ(87, 100)


def test_controls():
    ops = list(permutations())

    def after(schedule):
        v = ((1, 0),) + ((0, 0),) * 9
        for j in schedule:
            v = visit(v, ops[j])
        return v

    p, e = comparison(0), comparison(4)
    v = after(CHOICE)
    assert [complex(*z) for z in v] == [32 * SEVEN.get(w, 0) for w in WORDS]
    assert p(v) == QQ(13, 20) == weight("seven")
    assert e(v) == QQ(8275151, 625000000) == weight("seven", 4)
    assert majority(p(v), e(v))
    other = after((1, 0, 2, 3, 1, 0, 1))
    assert p(other) == QQ(2111, 3200) > p(v)
    assert not majority(p(other), e(other))


def test_shortest():
    rows = list(survey())
    assert [n for _, n, _ in rows] == [1, 2, 5, 14, 40, 110, 302, 830]
    assert all(not winners for _, _, winners in rows[:-1])
    assert sorted(rows[-1][2].values()) == [QQ(129, 200)] * 2 + [QQ(13, 20)]
