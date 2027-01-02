"""Two source tallies and conditional release tests. See POSITIVE_SOURCE.md."""

from fractions import Fraction as Q
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
SEVEN = run_path(str(HERE / "seven.py"))
WIDE = SEVEN["S"]
TANGENT = WIDE["T"]
DOORS = SEVEN["D"]
SITES = (19, 8, 21, 38, 23, 10, 3, 40)
MIRROR = dict(zip(SITES, (40, 23, 38, 21, 8, 3, 10, 19), strict=True))
DOUBLE = (8, 24, 9, 3, 0, 3, 9, 0)
SCALE = (1256, 3768, 1449, 579, 288, 579, 1449, 96)
MINIMUM = Q(65, 18)
GAIN = Q(193, 18)
A, B = Q(5, 13), Q(145, 338)


def tallies(left, right):
    return 23 * left - 3 * right, 55 * left - 3 * right


def score(pair):
    return Q(*tallies(*pair))


def coefficients():
    # Compare both linear forms on every basis vector of full turn counts.
    assert tuple(DOORS) == SITES
    assert min(DOUBLE) == 0 and min(SCALE) > 0
    for u in SITES:
        assert sorted(MIRROR.get(v, 0) for v in DOORS[u]) == sorted(DOORS[MIRROR[u]])
    for values, factor, pos in [(DOUBLE, 2, 0), (SCALE, 130, 1)]:
        weights = dict(zip(SITES, values, strict=True))
        for u in SITES:
            direct = 3 * weights[u] - sum(weights.get(v, 0) for v in DOORS[u])
            assert direct == factor * tallies(int(u == 8), int(u == 23))[pos]


def books(laps, rev, grants):
    """Predict from the six interior books. Open endpoint books last."""
    assert len(laps) == 104

    def read(u):
        return b"".join(SEVEN["event"](words, u) for words, _ in laps)

    interior = {u: read(u) for u in SEVEN["SITES"]}
    net = {19: 0, 40: 0}
    for u, book in interior.items():
        turns = book.count(0)
        assert turns == book.count(1) == book.count(2)
        net[u] = 6 * turns - len(book)
        assert net[u] == 104 * grants.get(u, 0)
    pair = tuple(
        SEVEN["received"](interior[u], rev, u, v) for u, v in ((3, 8), (10, 23))
    )
    fractions = tuple(Q(net[u], 3 * interior[u].count(0)) for u in (3, 10))
    for sites, (s, d) in (
        (SITES, tallies(*pair)),
        (tuple(MIRROR[u] for u in SITES), tallies(*pair[::-1])),
    ):
        assert s >= 0 and d > 0
        assert 2 * s == sum(net[u] * w for u, w in zip(sites, DOUBLE, strict=True))
        assert 130 * d == sum(net[u] * w for u, w in zip(sites, SCALE, strict=True))

    all_books = {**interior, 19: read(19), 40: read(40)}
    for u, book in all_books.items():
        assert book.count(0) == book.count(1) == book.count(2)
        assert 6 * book.count(0) - len(book) == net[u]
        for i, v in enumerate(DOORS[u]):
            if v:
                assert book.count(i) == SEVEN["received"](all_books[v], rev, v, u)
    assert pair == tuple(sum(len(raw[i]) for _, raw in laps) for i in (0, 1))
    return pair, fractions


def contrast(values):
    x, y, z = values
    return (y - x) / (z - y)


def model(pair, b, c, scale):
    # Synthetic positive-mass account, lambda zero, using fixed radii and gains.
    left, right = pair
    z = Q(left - right, left + right) / A
    assert -2 <= z <= 2 and A < b < c <= Q(1, 2)
    mass = scale * (1 + c * z) / (1 + b * z)
    assert mass >= 0
    for slope in (A, -A):
        tide = (b - slope) / (2 * (c - b))
        radius = scale * (2 + 1 / tide)
        rest = 1 - 2 * scale / radius
        f2 = 1 - 2 * mass / radius
        assert f2 > 0 and rest > 0
        assert f2 / rest == (1 + slope * z) / (1 + b * z)
        assert scale / (radius * rest) == tide
        if b == B:
            assert tide >= (Q(5, 16) if slope == A else Q(275, 48))
    return mass


def controls(pairs):
    # The same proposed ratios admit both fraction orientations, two
    # different additive baselines and a different monotone source entirely.
    for sign in (1, -1):
        for p in pairs:
            pair = p[::sign]
            for base in (MINIMUM, MINIMUM + 1):
                scale = base + Q(20, 39)
                c = (base * B + Q(20, 39)) / scale
                m = model(pair, B, c, scale)
                assert m == base - MINIMUM + GAIN * score(pair)
            model(pair, Q(6, 13), Q(1, 2), Q(1))


def first_difference(original, wider):
    # X=0 and Y=260, inside the first purchase. The first nine
    # signed receipt/issue pairs of 40 coincide, the ninth mark differs.
    books40 = []
    for trial, expected in ((original[0], 123), (wider[1], 126)):
        words, marks = trial[2]
        local = SEVEN["event"](words, 40)[:18]
        assert local[::2] == bytes([3] * 9)
        assert marks[1][:9] == [120] * 6 + [123, 123, expected]
        books40.append(local)
    assert books40[0] == books40[1]


def scan(rev, original, wider, mixed):
    X, Y = {}, {}
    for expected, (grant, start, *laps) in zip(
        TANGENT["GRANTS"], original, strict=True
    ):
        assert grant == [3, expected, 10, 1040 - expected] and start == [121, 122]
        p, fs = books(laps, rev, {3: expected, 10: 1040 - expected})
        X[expected] = p
        for pair, f in zip((p, p[::-1]), fs, strict=True):
            assert GAIN * score(pair) == MINIMUM + f
            left, right = pair
            assert f == Q(16 * (9 * left - 4 * right), 3 * (55 * left - 3 * right))
    for y, (grant, start, *laps) in zip(WIDE["FORECAST"], wider, strict=True):
        assert grant == [8, y, 23, 1040 - y] and start == [121, 122]
        p, fs = books(laps, rev, {8: y, 23: 1040 - y})
        assert fs == (0, 0)
        Y[y] = p
        if 0 < y < 1040:
            a = X[2 * y - 520]
            assert p == tuple(2 * n for n in a)
            assert tallies(*p) == tuple(2 * n for n in tallies(*a))
            assert score(a) == score(p)
    assert [score(p) for p in Y.values()] == [
        0,
        Q(65, 193),
        Q(5, 13),
        Q(65, 161),
        Q(65, 157),
    ]
    assert score(X[520]) == Q(5, 13)
    first_difference(original, wider)
    for sign in (1, -1):
        old = tallies(*X[0][::sign])
        new = tallies(*Y[260][::sign])
        assert old[0] > 0 and Q(new[0], old[0]) == Q(new[1], old[1]) == 2
    assert MINIMUM / (MINIMUM + Q(20, 39)) == Q(169, 193)
    contrast_rows = [Y[i] for i in (0, 520, 1040)]
    assert contrast([score(p) for p in contrast_rows]) == Q(157, 12)
    assert contrast([score(p[::-1]) for p in contrast_rows]) == Q(12, 157)
    assert contrast([model(p, Q(6, 13), Q(1, 2), Q(1)) for p in contrast_rows]) == 25

    seven = []
    for (g, start, *laps), _ in mixed:
        assert start == [121, 122]
        p, _ = books(laps, rev, dict(zip(SEVEN["SITES"], g, strict=True)))
        seven.append(p)
    assert seven == [(104 * 198, 104 * r) for r in (150, 147, 147, 144, 144, 144, 144)]
    short = [seven[i] for i in (0, 1, 3)]
    assert contrast([score(p) for p in short]) == Q(581, 580)
    assert contrast([score(p[::-1]) for p in short]) == Q(111, 116)
    controls(list(X.values()) + list(Y.values()) + seven)


def check():
    coefficients()
    panels = [
        TANGENT["READ"](HERE / (name + ".json.gz"), module["DIGEST"])
        for name, module in (("tangent", TANGENT), ("wide", WIDE), ("seven", SEVEN))
    ]
    for rev, *blocks in zip((False, True), *panels, strict=True):
        assert all(block[0] == [rev, 0, 0, 0, 113, 118] for block in blocks)
        scan(rev, *(block[1:] for block in blocks))
        print(
            "Reversed",
            rev,
            "26 blocks. Positive tallies agree. Conditional contrasts 157/12 and 12/157.",
        )
    return True


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    check()
