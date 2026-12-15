"""Independent collision enumeration by saturating exactly the observed equalities."""

from fractions import Fraction
from itertools import combinations, product
import json
from math import gcd, log

import pytest

from . import overlap_cuts as a


def delta(p, q):
    return p[0] - q[0], p[1] - q[1]


def det(u, v):
    return u[0] * v[1] - u[1] * v[0]


def patterns():
    candidates = {delta(x, y) for y, x in combinations(a.TEN, 2)}

    def close(generators):
        # The lattice index is the gcd of all maximal minors.
        d = gcd(*(det(x, y) for x, y in combinations(generators, 2)))
        if d:
            return frozenset(
                v for v in candidates if all(det(x, v) % d == 0 for x in generators)
            )
        step = gcd(*(x for v in generators for x in v))
        axis = next(iter(generators))
        return frozenset(
            v
            for v in candidates
            if det(axis, v) == 0 and v[0] % step == v[1] % step == 0
        )

    lattice = {frozenset()}
    for v in candidates:
        lattice.update([close(s | {v}) for s in lattice])
    return {
        tuple(
            next(j for j, y in enumerate(a.TEN) if x == y or delta(x, y) in s)
            for x in a.TEN
        )
        for s in lattice
    }


def test_all_kernels_and_gaps():
    cases = a.profiles()
    assert cases.keys() == patterns()
    assert len(cases) == 55 and len(set(cases.values())) == 17
    ratios = {a.tests(profile) for profile in cases.values()}
    assert min(left for left, _ in ratios) == Fraction(729, 256) > 1
    assert min(max(x, 1 / x) for _, x in ratios) == Fraction(1024, 729) > 1
    assert sum(x > 1 for _, x in ratios) == 1
    report = a.report()
    assert json.loads(a.OUT.read_text()) == json.loads(json.dumps(report))
    for (singles, six, eight, ten), record in zip(
        sorted(set(cases.values())), report["rows"], strict=True
    ):

        def score(ranks):
            return sum(k * log(k) for k in ranks) / sum(ranks)

        d3, d6, d8, d10 = map(score, (singles, six, eight, ten))
        z2 = (d3 + 2 * d6) / 3
        z3 = (16 * d8 + 10 * d10) / 27
        assert 2 * z2 - d3 - z3 == pytest.approx(
            record["overlap_margin_nats"], abs=1e-11
        )
        assert d10 - 2 * d8 == pytest.approx(
            record["edge_slope_per_symmetric_weight"], abs=1e-11
        )


def test_sign_and_constant_controls():
    for x, y, n, positive in ((1, 3, 7, True), (1, 2, 4, False), (0, 0, 1, False)):
        marks = [(i * x + j * y) % n for i, j in a.TEN]
        ranks = a.profiles()[tuple(marks.index(v) for v in marks)]
        assert (a.tests(ranks)[1] > 1) == positive
    # Each boundary contributes either twice or zero to the contrast.
    for left, right in product(range(4), repeat=2):

        def cut(cells):
            return int((left in cells) != (right in cells))

        gap = cut({0, 1}) + cut({1, 2}) - cut({1}) - cut({0, 1, 2})
        assert gap == 2 * int({left, right} == {0, 2})


@pytest.mark.parametrize("coefficient", [449, 701])
def test_connected_interfaces_and_unseen_pair(coefficient):
    # G, H, I and the exterior. The six weights are affine in the dial.
    s, p = 2 * log(2) / 3, 4 * log(2) / 9 + log(3) / 3
    for t in (-1 / 8, 0, 1 / 8):
        triple = s + log(3) / 3 + t * coefficient * log(3) / 62720
        weights = {
            "GH": s - p / 2,
            "GI": s - p / 2,
            "HI": (2 * p - s - triple) / 2,
            "GX": p - s,
            "HX": (s - p + triple) / 2,
            "IX": (s - p + triple) / 2,
        }
        assert min(weights.values()) > 0

        def area(names):
            return sum(
                w for (x, y), w in weights.items() if (x in names) != (y in names)
            )

        for name in ("G", "H", "I", "GH", "GI", "GHI"):
            assert area(name) == pytest.approx((s, p, triple)[len(name) - 1])
        assert area("HI") == pytest.approx(3 * s - 2 * p + triple)
        assert area("HI") - p > 0.19
        if t == 0:
            assert area("HI") - p == pytest.approx(2 * log(4 / 3) / 3)
