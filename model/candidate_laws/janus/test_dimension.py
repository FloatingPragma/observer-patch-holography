"""Sharp dimension tests on the collection order in native Janus books."""

from itertools import combinations, product

import pytest

from .fields import causal
from .fields.dimension import MARKS, chart, compare, dot, first, selections, witnesses


PAIRS = (7, 11, 23, 51, 47, 63)
TRIPLES = (79, 39, 27, 19)  # indexed by the omitted mark

# Disjoint alternatives found by searching for four marks with four positions
# of slack on the excluded side. Witness homes and lags are recomputed below.
GROUPS = (
    (0, 42, 55, 56), (1, 43, 52, 58), (2, 40, 54, 59), (3, 41, 53, 57),
    (4, 39, 49, 68), (5, 36, 51, 70), (6, 38, 50, 71), (7, 37, 48, 69),
    (8, 26, 62, 67), (9, 27, 61, 64), (10, 24, 63, 66), (11, 25, 60, 65),
    (12, 31, 33, 76), (13, 28, 35, 78), (14, 30, 34, 79), (15, 29, 32, 77),
    (16, 21, 47, 74), (17, 23, 44, 73), (18, 22, 46, 75), (19, 20, 45, 72),
)


@pytest.fixture(scope="module", params=[20, 80])
def native(request):
    n = request.param
    seed, digest = {
        20: (1044, "89bc5f41f0757bc5e8c0a0edf2171f8464143786009469d553f87152470a1f79"),
        80: (2012, "880f3dc88185128da57bf1840065fd5a041c29d7f3bc92e646aee6c09e51d05b"),
    }[n]
    data = causal.replay(n, seed, n-1, 2)
    assert data["digest"] == digest
    dist = []
    for row in data["arrivals"]:
        indexed = {h: lag for lag, layer in enumerate(row) for h in layer}
        dist.append([indexed[i] for i in range(n)])
    return dist, chart(data["seals"])


def test_all_lags(native):
    dist, points = native
    for i, j in product(range(len(dist)), repeat=2):
        assert first(points, i, j) == dist[i][j] == dist[j][i]


def test_two_directions(native):
    dist, _ = native
    n = len(dist)
    marks = MARKS[n]
    # One author per nonempty proper subset, in combinations order.
    chosen = (*marks, 1, 2, 5, 12, 11, 15, 4, 6, 9, 19) if n == 20 else (
        *marks, *PAIRS, *reversed(TRIPLES))
    for (part, outside), home in zip(selections(marks), chosen, strict=True):
        assert max(dist[home][i] for i in part) <= (2 if n == 20 else 4)
        assert min(dist[home][i] for i in outside) >= (3 if n == 20 else 7)
    if n == 80:
        assert sorted(i for team in GROUPS for i in team) == list(range(80))
        assert all(len(list(witnesses(dist, team, 4))) == 14 for team in GROUPS)


def test_three_layers(native):
    hops, points = native
    homes = len(points)
    gap = 2 if homes == 20 else 5
    # Cosines for 0, L and 2L on the unit sphere, L=acos(1/200).
    sphere = ((1, 1), (1, 200), (-19999, 20000))
    layers = ((1, 200), (1+gap, 1), (1+2*gap, 200))  # publication, flat radius in 200ths
    for i, j in product(range(homes), repeat=2):
        u, v = points[i], points[j]
        a, b = dot(u, v), dot(u, u)*dot(v, v)
        k = hops[j][i]
        assert b > 0 and k == hops[i][j]
        assert compare(a, b, 1, 200) > 0 if k <= gap else a < 0
        if 0 < k <= 2*gap:
            assert 625*a*a < 576*b
        if k == 2*gap+1:
            assert a*a == b
        for (start, r), (end, s) in product(layers, repeat=2):
            if start > end:
                continue
            n = (end-start)//gap
            causal = k <= end-start
            assert (compare(a, b, *sphere[n]) >= 0) == causal
            # Flat space with squared time step 99999/100000.
            p = 5*(r*r+s*s)-199998*n*n
            assert (compare(a, b, p, 10*r*s) >= 0) == causal


def test_radial_constraints(native):
    dist, points = native
    if len(dist) == 20:
        return

    def chord(i, j, num, den):
        u, v = points[i], points[j]
        return compare(dot(u, v), dot(u, u)*dot(v, v), num, den)

    assert dist[20][23] == 1 and chord(20, 23, 93, 100) < 0
    assert dist[2][20] == 3 and chord(2, 20, 187, 250) > 0
    # (1-187/250)/(1-93/100) = 18/5 < (5+sqrt(5))/2.
    assert 63*100*5 == 250*7*18 and 11**2 < 5*5**2


def test_no_five_position_margin(native):
    dist, _ = native
    if len(dist) != 80:
        return
    # For each possible excluded pair, can a ball include the other
    # pair and still leave a gap of at least five to both exclusions?
    pairs = list(combinations(range(80), 2))
    possible = {}
    for i, j in pairs:
        options = set()
        for row in dist:
            radius = max(row[i], row[j])
            if radius <= 5:
                options.update(combinations((k for k, d in enumerate(row)
                                             if d >= radius+5), 2))
        possible[i, j] = options
    # Every pair can serve as both the included and the excluded pair.
    for (i, j), outside in possible.items():
        for k, m in outside:
            if j < k and (i, j) in possible[k, m]:
                assert any(other not in possible[pair] for pair, other in (
                    ((i, k), (j, m)), ((j, m), (i, k)),
                    ((i, m), (j, k)), ((j, k), (i, m))))
