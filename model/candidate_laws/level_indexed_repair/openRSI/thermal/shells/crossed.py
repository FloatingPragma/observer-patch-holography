"""Local count recovery, rank and source tests on the crossed panel. See CROSSED.md."""

from collections import Counter
from fractions import Fraction as Q
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
P = run_path(str(HERE / "positive_source.py"))
S = P["SEVEN"]
D = S["D"]
READ = S["S"]["T"]["READ"]
DIGESTS = {
    "crossed_partial": "f409238b42f13392d35ec5971f1b1587519604d5dc42ce0acdfef9e5bed8a63b",
    "crossed": "3bc46532235b6ec3464a7c52d27ac97a2db0a17d1556c23a45b839df63abd265",
    "crossed_reports": "7bad0e08a725798f51520c775dfc5cd139fcbd4d9f4adc008330fca9bff37ed3",
    "crossed_extra": "d51572832de68279ba5aadeabe7800055ab96372cd2dbab6a2b4c16a21a9ecae",
}
EDGE = Counter({72: 1, 552: -3, 648: -3})
STATIONS = (3, 10, 8, 23)
# 24 times each proposed weight in terms of (L, R).
WEIGHTS = {
    19: (24, 0),
    40: (0, 24),
    21: (27, 9),
    38: (9, 27),
    8: (72, 0),
    23: (0, 72),
    3: (21, 55),
    10: (55, 21),
}


def local(u, report, opening):
    """One delivered pair, with the registered opening counts subtracted."""
    x, y = (a - b for a, b in zip(report, opening, strict=True))
    if u == 19:
        return x, y + (-3 * x - y) % 24
    if u == 40:
        return x + (-3 * y - x) % 24, y
    return x + 1, y + 2


def trial(row, reports, start, rev):
    grants, words, marks = row
    g = Counter(dict(zip(STATIONS, grants, strict=True)))
    b = {u: S["event"](words, u) for u in D}
    n, issued = {}, {}
    for u, doors in D.items():
        t = b[u].count(0)
        for i, v in enumerate(doors):
            assert b[u].count(i) == t
            if v:
                assert S["received"](b[v], rev, v, u) == t
        issued[u] = 3 * t
        n[u] = len(b[u]) - issued[u]
        assert issued[u] - n[u] == g[u]
    left = S["received"](b[3], rev, 3, 8)
    right = S["received"](b[10], rev, 10, 23)
    pair = left, right
    assert pair == (n[19], n[40]) == tuple(map(len, marks))
    assert left % 3 == right % 3 == (3 * left + right) % 8 == 0
    for u, report in zip(D, reports, strict=True):
        assert local(u, report, start) == pair
    assert reports[0] == [start[0] + left, marks[0][-1]]
    assert reports[-1] == [marks[1][-1], start[1] + right]
    lag = (start[1] + right - marks[0][-1], start[0] + left - marks[1][-1])
    assert 0 <= lag[0] <= 8 and 0 <= lag[1] <= 10

    w = {**n, 8: issued[8], 23: issued[23], 3: n[3] + g[23], 10: n[10] + g[8]}
    for u, (a, c) in WEIGHTS.items():
        assert 24 * w[u] == a * left + c * right
    for sign in (1, -1):
        s, d = P["tallies"](*pair[::sign])
        assert 0 <= s < d
        for u, coefs in WEIGHTS.items():
            a, c = coefs[::sign]
            # r = 2(23c+3a)/(55c+3a), M = s/d. Clear the denominators.
            assert d * (23 * c + 3 * a) - s * (55 * c + 3 * a) == 96 * 24 * w[u] > 0
    if sum(grants[:2]) == 1040:
        for u, sign in ((3, 1), (10, -1)):
            f = Q(g[u], issued[u])
            assert P["GAIN"] * P["score"](pair[::sign]) == P["MINIMUM"] + f
    return pair, (n[21], n[38]), n[3], lag


def rank(equations):
    pivots = {}
    for triples in equations:
        row = Counter()
        for k, v in triples:
            row[k] += Q(v)
        row = {k: v for k, v in row.items() if v}
        while row:
            j = max(row)
            d = row.pop(j)
            if j not in pivots:
                pivots[j] = {k: -v / d for k, v in row.items()}
                break
            for k, v in pivots[j].items():
                row[k] = row.get(k, 0) + d * v
                if not row[k]:
                    del row[k]
    return len(pivots)


def nonflat(pairs, extra, at3):
    for j in range(5, 12):
        assert pairs[24 * j, 264][0] == pairs[24 * (j + 1), 192][0]
    assert pairs[120, 216][0] == 216 and pairs[192, 192][0] == 288
    assert (192, 264) in pairs
    counts = set()
    equations = []
    for (x, y), (c, d) in pairs.items():
        assert pairs[y, x] == (d, c)
        assert 8 * c == 9 * x + 3 * y and 8 * EDGE[c] == 9 * EDGE[x] + 3 * EDGE[y]
        counts.update((x, y, c, d))
        equations.append(((c, 8), (x, -9), (y, -3)))
    assert len(counts) == 170 and set(EDGE) < counts and rank(equations) == 168
    assert extra == {
        (72, 240): (171, 297),
        (240, 72): (297, 171),
        (480, 288): (648, 504),
    }
    for (x, y), (c, d) in extra.items():
        assert {x, y, c, d} <= counts and 8 * c == 9 * x + 3 * y
    assert rank([*equations, ((171, 8), (72, -9), (240, -3))]) == 169
    run_path(str(HERE / "crossed_flat.py"))["check"](pairs)
    core = counts - set(EDGE)
    a, b = (132, 180), (168, 144)
    assert a[0] * b[1] != a[1] * b[0]
    assert set((*a, *b, 528, 477, 288)) <= core
    for p, z in [(a, 528), (b, 477), ((552, 72), 648)]:
        assert at3[p] == z and 24 * z == 21 * p[0] + 55 * p[1]
    assert 24 * EDGE[648] - 21 * EDGE[552] - 55 * EDGE[72] == -64
    assert at3[72, 552] == 288 and 21 * 72 + 55 * 552 == 24 * 1328
    return core


def prices(rows, grants, core):
    # Equal endpoint ratios force equal masses under the stationary account.
    diffs = []
    for p, q in [
        ((156, 156), (312, 312)),
        ((99, 231), (144, 336)),
        ((144, 336), (180, 420)),
    ]:
        assert set((*p, *q)) <= core and p[0] * q[1] == p[1] * q[0]
        delta = [y - x for x, y in zip(grants[p], grants[q], strict=True)]
        assert sum(delta) == 0
        diffs.append(delta[:3])
    (a, b, c), (d, e, f), (g, h, i) = diffs
    assert a * (e * i - f * h) - b * (d * i - f * g) + c * (d * h - e * g) == -25525760

    old, new = (156, 156), (156, 468)
    assert set((*old, *new)) <= core
    first, second = rows[old], rows[new]
    assert S["event"](first[1], 19) == S["event"](second[1], 19)
    assert first[2][0][:2] == [121, 123] and second[2][0][:2] == [121, 121]
    for sign, answer in [(1, Q(26, 23)), (-1, Q(26, 81))]:
        s0, d0 = P["tallies"](*old[::sign])
        s1, d1 = P["tallies"](*new[::sign])
        assert s0 * s1 > 0 and Q(d0, d1) == answer
    menu = {tuple(g): p for p, g in grants.items()}
    scan = [menu[0, 0, y, 1040 - y] for y in (0, 520, 1040)]
    assert scan == [(72, 552), (312, 312), (552, 72)]
    swing = Q(*scan[2]) / Q(*scan[0])
    assert swing == Q(23, 3) ** 2
    assert (swing - 1) / 2 == Q(260, 9)
    assert (1 - 1 / swing) / 2 == Q(260, 529)
    for sign, k in [(1, Q(157, 12)), (-1, Q(12, 157))]:
        assert P["contrast"]([P["score"](p[::sign]) for p in scan]) == k
        # Independent synthetic check with the two endpoint radii of CROSSED.md.
        lo, hi = sorted(P["score"](p[::sign]) for p in scan[::2])
        radii = (Q(2), Q(46, 55))[::sign]
        fall = [(hi - lo) / r**2 for r in radii]
        assert fall[0] / fall[1] == (radii[1] / radii[0]) ** 2
        growth = [(r - 2 * lo) / (r - 2 * hi) for r in radii]
        assert max(growth) / min(growth) == swing and min(growth) > 1
        assert max((hi - lo) / (r - 2 * hi) for r in radii) > Q(260, 9)
    assert P["contrast"]([P["model"](p, Q(6, 13), Q(1, 2), Q(1)) for p in scan]) == 25


def partial_test(case, rev, grants, core):
    """One interrupted turn and the unique additive extension of the four weights."""
    (g, words, marks), reports = case
    assert g == [23, 1017, 0, 0]
    books = {u: S["event"](words, u) for u in D}
    n = {}
    net = Counter(dict(zip(STATIONS, g, strict=True)))
    residual = {}
    for u, doors in D.items():
        counts = [books[u].count(i) for i in range(3)]
        n[u] = len(books[u]) - sum(counts)
        assert sum(counts) - n[u] == net[u]
        if len(set(counts)) > 1:
            residual[u] = tuple(counts)
        for k, v in enumerate(doors):
            if v:
                assert counts[k] == S["received"](books[v], rev, v, u)
    assert residual == {
        8: (99, 98, 98),
        21: (64, 63, 63),
        10: (476, 476, 477),
        3: (199, 199, 200),
    }
    assert tuple(n[u] for u in (19, 40, 21, 38)) == (99, 213, 190, 276)
    assert set((99, 213, 276)) <= core and 3 * 99 + 9 * 213 - 8 * 276 == 6
    assert tuple(map(len, marks)) == (99, 213)
    assert reports[0] == [220, 333] and reports[-1] == [216, 335]
    assert local(19, reports[0], (121, 122)) == (99, 231)
    assert local(40, reports[-1], (121, 122)) == (105, 213)

    # The four pure columns and three mixtures fix their relative multipliers.
    basis = [(216, 96), (96, 216), (552, 72), (72, 552)]
    for i, p in enumerate(basis):
        assert grants[p] == tuple(1040 * int(k == i) for k in range(4))

    def combine(grant):
        return tuple(
            sum(Q(gj * coord, 1040) for gj, coord in zip(grant, col, strict=True))
            for col in zip(*basis, strict=True)
        )

    assert grants[156, 156] == (520, 520, 0, 0)
    assert grants[312, 312] == (0, 0, 520, 520)
    assert grants[99, 231] == (18, 962, 5, 55)
    a, b = combine((18, 962, 0, 0))
    c, d = combine((0, 0, 5, 55))
    assert a * d != b * c
    assert all(combine(v) == p for p, v in grants.items())
    x, y = combine(g)
    assert (x, y, (9 * x + 3 * y) / 8, (3 * x + 9 * y) / 8) == (
        Q(2565, 26),
        Q(5547, 26),
        Q(19863, 104),
        Q(28809, 104),
    )
    assert y / x * Q(96, 216) == Q(7396, 7695) != Q(213 * 96, 99 * 216)


def offsets(pairs, grants, extra_grants):
    """Two independent doublings and a four-corner test with free gains."""
    corners = ((192, 192), (192, 264), (264, 192), (264, 264))
    assert all(p in pairs for p in corners)
    for left, right in ((72, 240), (240, 72)):
        assert grants[2 * left, 2 * right] == tuple(
            2 * g for g in extra_grants[left, right]
        )
    assert 72**2 - 240**2 != 0
    for x, y in ((0, 0), (100, 100), (-24, 60), (3, 10)):
        # Any gain cancels from the two ratios of ratios.
        def ratio(p):
            return Q(p[1] + y, p[0] + x)

        a, b, c, d = map(ratio, corners)
        assert b / a - 1 == Q(72, 192 + y) and a / c - 1 == Q(72, 192 + x)
        assert d / a == (b / a) / (a / c)
        same = []
        for left, right in ((72, 240), (240, 72)):
            same.append(ratio((left, right)) == ratio((2 * left, 2 * right)))
            assert same[-1] == (left * y == right * x)
        assert all(same) == (x == y == 0)
        if (x, y) == (3, 10):
            assert same == [True, False]
        for (left, right), (u, v) in pairs.items():
            assert 8 * u + 9 * x + 3 * y == 9 * (left + x) + 3 * (right + y)
            assert 8 * v + 3 * x + 9 * y == 3 * (left + x) + 9 * (right + y)


def check():
    def archive(name):
        return READ(HERE / (name + ".json.gz"), DIGESTS[name])

    data, reports = archive("crossed"), archive("crossed_reports")
    extra, partial = archive("crossed_extra"), archive("crossed_partial")
    menu = list(run_path(str(HERE / "acquire_crossed.py"))["menu"]())
    assert len(menu) == 1330 and len(set(menu)) == 1330
    assert all(sum(g) == 1040 for g in menu[:1327])
    for rev, (key, start, base), marks, (add, tail), case in zip(
        (False, True), data, reports, extra, partial, strict=True
    ):
        assert key == [rev, 0, 0, 0, 113, 118] and start == [121, 122]
        assert len(base) == len(marks) == 1328
        pairs, extra_pairs, at3, grants, rows = {}, {}, {}, {}, {}
        extra_grants = {}
        maxlag = [0, 0]
        for g, row, report in zip(menu, base + add, marks + tail, strict=True):
            assert tuple(row[0]) == g
            p, inner, n, lag = trial(row, report, start, rev)
            maxlag = list(map(max, maxlag, lag))
            if sum(g) == 1040:
                pairs[p], at3[p], grants[p], rows[p] = inner, n, g, row
            else:
                extra_pairs[p] = inner
                extra_grants[p] = g
        assert len(pairs) == 1327 and maxlag == [8, 10]
        core = nonflat(pairs, extra_pairs, at3)
        offsets(pairs, grants, extra_grants)
        prices(rows, grants, core)
        partial_test(case, rev, grants, core)
        print(
            "Reversed",
            rev,
            "1330 complete purchases. Raw counts fail at 3 and, with partial turns, at 38.",
        )
    return True


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    check()
