"""Independent checks of the finite-window transfer and the charge reader."""

from fractions import Fraction as F
from itertools import combinations
from math import sqrt

from ..strings.study import amplitude
from ..work.rule import exchange
from .path import aperture, budget, drift, path, radial, span, windows, witness
from .study import patterns, prefix


def test_stations_and_windows():
    route, companion = path()
    assert (route[0], route[-1], companion) == (1557807087, 1557806850, 1557806862)
    for row, (layers, fraction) in zip(
        windows(route), [(178, 0.02317), (86, 0.53421)], strict=True
    ):
        assert row["layers"] == layers and row["fraction_min"] > fraction
        assert row["start"] - layers >= 2 and row["end"] + layers + 2 < len(route)
    assert route[180] == 1557803291 and route[275] == 1557806428
    assert route[88] == 1557807060 and route[366] == 1557804900


def test_relative_law_and_conservative_margin():
    t = (1 + sqrt(82)) / 2
    for s, prob in enumerate(span(13)[9:], 9):
        direct = sum(
            abs(amplitude((start, *middle, start + s - 1), t)) ** 2
            for start in (0, 1)
            for middle in combinations(range(start + 1, start + s - 1), 7)
        )
        assert abs(direct - float(prob)) < 1e-13
    data = witness()
    assert data["length"] == 279 and 0 < data["lost"] < F(20065, 10**9)
    assert data["price_max"] < F(448114, 10**6)
    assert data["floor_min"] > F(461162, 10**6)
    assert data["fraction_min"] > F(5342, 10000)
    # Omitting most of the relative tails invalidates this certificate.
    assert witness(length=10)["fraction_min"] < 0


def test_all_cuts_and_reverse_payments():
    for p in (0, 1):
        cap = budget(456, p)
        assert (max(cap), sum(cap)) == ((16, 7238), (36, 16221))[p]
        for word in patterns(p):
            f = prefix(word)
            assert f[-1] == 3 * p
            # Stock i can cross cuts i+1 through i+447.
            for i, label in enumerate(word):
                least = min(cap[i : i + 447])
                out = exchange(label, 0, f[i + 1], least - f[i + 1] ** 2)
                assert out.admitted and out.term.flux == f[i]
                back = exchange(0, label, f[i], out.reserve)
                assert back.admitted and back.term.flux == f[i + 1]
                assert back.reserve == least - f[i + 1] ** 2


def test_profile():
    assert abs(float(aperture()) - 0.22148204260214366) < 1e-13
    assert radial(range(9), 0)["moment"] == -3
    assert radial(range(9), 1)["moment"] == F(29, 3)
    for xs in [
        tuple(range(9)),
        (1, 2, 20, 22, 23, 108, 109, 110, 451),
        tuple(range(10, 451, 50)),
    ]:
        neutral = radial(xs, 0)
        assert neutral["center"] == F(1, 9) and neutral["total"] == 0
        assert F(1, 9) <= neutral["inside"] <= F(1, 3) and neutral["moment"] <= -3
        positive = radial(xs, 1)
        assert positive["center"] == positive["inside"] == 0
        assert positive["total"] == 1 and positive["moment"] >= F(29, 3)
        assert radial(xs, 0, True) == dict(center=0, inside=0, total=0, moment=0)
        assert radial(xs, 1, True)["center"] == F(1, 9)


def test_motion_and_conjugate():
    actual = drift()
    assert all(F(1, 10) < t < F(12, 100) for t in actual)
    assert abs(float(actual[4]) - 0.10852253343238871) < 1e-14
    assert 0 < drift(True)[4] < F(3, 10**6)
