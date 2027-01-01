"""Finite record clocks, including their failure on an irregular chart."""

from collections import Counter
from fractions import Fraction
from itertools import product
from pathlib import Path
from runpy import run_path

import pytest


HERE = Path(__file__).parent / "experiments" / "clock_crossing" / "diamond"
R = run_path(str(HERE / "read.py"))
C = run_path(str(HERE / "cadence.py"))
F = run_path(str(HERE / "four.py"))


def test_triangle_correction_and_inverse():
    def norm(u, v):
        return max(abs(u), abs(v), abs(u+v))

    points = list(product(range(-10, 11), repeat=2))
    directions = [(i, j) for i, j in product(range(-1, 2), repeat=2) if norm(i, j) == 1]
    lattice = {(u, v): {(u+i, v+j) for i, j in directions} for u, v in points}
    for a in range(5):
        for b in range(a+1):
            r = a+b
            for n in range(r, 10):
                height = {p: n+1-norm(*p)-norm(p[0]-a, p[1]-b) for p in points}
                counts = Counter({p: m for p, m in height.items() if m > 0})
                assert R["measure"](lattice, counts) == R["forecast"](n, a, b)
                assert R["inverse"](counts) == ((n, a, b) if n > r else None)
            for h in (1, 2, 3):
                t = max(1, r+a)
                samples = [R["forecast"](t+h*j, a, b) for j in range(5)]
                assert C["decode"](samples[:4]) == (
                    (t, h, a, b), samples[-1], (t+4*h-r, t+4*h+r))
                samples[1] += 1
                assert C["decode"](samples[:4]) is None


@pytest.mark.parametrize("key, expected", [
    ("whole", (2250, 2007, 2030, 0, 84, 2166, 1118, 872, 262, 1920, 1920)),
    ("reverse", (2250, 1996, 2020, 0, 84, 2166, 1121, 875, 262, 1920, 1920)),
    ("patch", (2208, 2208, 2208, 0, 0, 2208, 2208, 1956, 264, 1956, 1956)),
    ("thin", (2250, 12, 111, 40, 84, 2128, 70, 0, 70, 135, 44)),
])
def test_preliminary_bank(key, expected):
    names = ("asked graph_counts graph_sum no_path no_sector tested exact positive raw "
             "inferred identified").split()
    assert R["compare"](key) == dict(zip(names, expected, strict=True))


@pytest.mark.parametrize("key", list(R["DIGESTS"]))
def test_return_predictions(key):
    totals = R["monitors"](key)
    if key == "thin":
        assert totals == dict(asked=236, refused=218, answered=18, shape=0, volume=0,
                              near=0, far=2, both=0, direct=11, all=0)
    else:
        assert totals == dict(asked=236, answered=236, shape=236, near=236, far=236,
                              both=236, direct=236, all=236, volume=236 if key == "patch" else 108)


def test_same_brackets_different_counts():
    data = R["load"]("patch")
    book = R["R"]["Books"](data)
    adj = R["neighbourhood"](book.graph)
    census = R["reader"](book, 1338, 5)
    for u, volume in [(306, 6048), (320, 7020)]:
        counts = census(u, 17)
        assert counts == Counter(v for v, _ in book.interval(1338, 5, u, 17))
        assert R["measure"](adj, counts) == volume
        assert R["central_event"](book, 1338, u, 5, 17) == (6, 18)


def test_concatenation_control():
    data = R["load"]("whole")
    book = R["R"]["Books"](data)
    adj = R["neighbourhood"](book.graph)
    first, second = (R["reader"](book, u, i) for u, i in [(2302, 5), (1448, 11)])
    assert [R["measure"](adj, m) for m in
            (first(1448, 11), second(1510, 17), first(1510, 17))] == [864, 864, 6866]
    assert 6866 < 8*864


@pytest.mark.parametrize("key, expected, corrected, raw", [
    ("4", (360, 154, 107, 154), (347, 235, 203), (350, 223, 198)),
    ("202", (360, 331, 271, 294), (333, 254, 249), (337, 312, 279)),
    ("3", (360, 60, 27, 60), (238, 132, 104), (249, 207, 158)),
    ("thin", (360, 0, 0, 0), (0, 0, 0), (0, 0, 0)),
    ("2", (414, 0, 0, 0), (332, 271, 240), (355, 309, 269)),
])
def test_four_samples(key, expected, corrected, raw):
    direct, tables = C["trial"](key)
    asked, accepted, hits, returns = expected
    assert direct["asked"] == direct["uneven"] == asked
    assert direct["accepted"] == direct["time"] == direct["sector"] == accepted
    assert direct["refused"] == asked-accepted
    assert direct["scored"] == accepted and direct["hit"] == hits
    assert direct["both"] == direct["returns"] == returns
    assert direct["no_return"] == accepted-returns
    assert direct["false_accept"] == 0
    assert direct["bare"] == direct["bare_hit"] == (6 if accepted else 0)
    for counts, (timed, unique, correct) in zip(tables, (corrected, raw), strict=True):
        assert counts["timed"] == counts["right"] == timed
        assert counts["answered"] == counts["scored"] == unique
        assert counts["hit"] == correct and counts["tied"] == timed-unique
        assert counts["refused"] == asked-timed and counts["false_accept"] == 0


@pytest.mark.parametrize("r", [4, 5, 6])
def test_window_identity_and_cost_box(r):
    # Coefficients of each arbitrary, possibly different, local tick.
    def cover(starts, width):
        return Counter(i for j in starts for i in range(j, j+width))

    left = cover(range(2, 4*r, 2), 2*r)
    right = cover(range(2, 2*r+1, 2), 4*r-2)
    assert left == right
    k = Fraction(2*r-1, r)
    assert k*k > 3
    if r > 4:
        assert cover(range(2, 2*r, 2), 2) == cover([2], 2*r-2)
        for x, y in product((0, Fraction(1, r-1)), repeat=2):
            assert k-x-y > 0
            assert 2*(k-x-y)**2 > 3*((1-x)**2+(1-y)**2)
    if r == 6:
        epsilon = Fraction(9, 200)
        limit = (1+epsilon)/(r-1)
        for x, y in product((0, limit), repeat=2):
            lower = k-epsilon-x-y
            assert lower > 0
            assert 2*lower**2 > 3*((1-x)**2+(1-y)**2)


def test_four_reader_archive():
    old = run_path(str(F["OLD"] / "books.py"))
    for name in ("4", "202", "3", "reverse", "thin", "2"):
        _, stats = F["verify"](old["load"](name), 4)
        assert stats["asked"] == 45
        assert (stats["matched"], stats["missing"]) == ((7, 2) if name == "thin" else (45, 0))


@pytest.mark.parametrize("key", list(F["DIGESTS"]))
def test_four_reader_replay(key):
    data = F["load"](key)
    for r, total, thin in [(4, 45, 3), (5, 72, 9), (6, 87, 13)]:
        group, counts = F["verify"](data, r)
        assert group is not None and counts["asked"] == total
        assert counts["matched"] == (thin if key == "thin" else total)
        assert counts["missing"] == (3 if key == "thin" and r == 6 else 0)
        assert counts["inset"] == (45 if r == 4 and key != "thin" else 0)


def test_direct_ticket_check_at_largest_radius():
    # Independently walk actual issue/receipt cuts. Do not use the bit propagation.
    data = F["load"]("patch")
    book = R["R"]["Books"](data)
    group = F["arms"](book.graph, 1338, 6)
    assert group == (306, 2140, 3072)
    for u, v, k, d in F["comparisons"](book.graph, 1338, group, 6):
        assert book.stamp(u, v, 3*(k+d))//3 == k
        assert book.stamp(v, u, 3*(k+2*d-1)) < 3*(k+d) <= book.stamp(v, u, 3*(k+2*d))


def test_quad_bounds():
    # The short diagonal uses only the first five even side starts.
    side = Counter(i for j in range(2, 12, 2) for i in range(j, j+12))
    short = Counter(i for j in range(2, 14, 2) for i in range(j, j+10))
    assert side == short
    for a, b, c, d in product((Fraction(0), Fraction(1, 5)), repeat=4):
        u, v = a+c, b+d
        diagonal = (Fraction(11, 6)-u)**2 + (Fraction(5, 6)-v)**2
        upper = sum((1-x-y)**2 for x, y in product((a, c), (b, d)))
        bound = Fraction(1, 18)+2*u/15+(Fraction(32, 15)-2*u)*v
        assert diagonal-upper >= bound >= Fraction(1, 18)
        assert (diagonal-upper == Fraction(1, 18)) == (u+v == 0)


@pytest.mark.parametrize("key", list(F["DIGESTS"]))
def test_quad_selection_and_brackets(key):
    data = F["load"](key)
    centre, quad, stats = F["verify_quad"](data)
    if key == "patch":
        assert (centre, quad) == (1338, (320, 1330, 3082, 1364))
    else:
        assert (centre, quad) == (2274, (838, 1470, 2534, 2254))
        arms, star = F["verify"](dict(data, centre=centre), 6)
        assert arms == (872, 1868, 2138)
        assert star["asked"] == 87 and star["matched"] == (12 if key == "thin" else 87)
    assert stats["asked"] == 140 and not stats["missing"]
    assert stats["matched"] == (22 if key == "thin" else 140)


def test_seven_reader_countermodel():
    # Lengths in hundredths. The last three pairs have angle 120 degrees.
    for i, j, d in ((1, 0, 4), (2, 0, 3), (1, 2, 1),
                    (1, 1, 8), (1, 2, 7), (2, 2, 6)):
        a, b = [0, 296, 295][i], [0, 296, 295][j]
        cost = 96*((i == 1)+(j == 1))
        square = (a-b)**2 if d == 1 else a*a+b*b+a*b
        lower = 100*(d-1)-cost
        assert lower < 0 or lower**2 < square
        assert 100*d >= cost and square <= (100*d-cost)**2
    for key in F["DIGESTS"]:
        stats = F["countermodel"](F["load"](key))
        assert stats["asked"] == 1080
        assert (stats["matched"], stats["missing"]) == ((128, 31) if key == "thin" else (1080, 0))
