"""Exact limits on the paid answers and a timing prediction. See PRICE_LIMIT.md."""

from fractions import Fraction as Q
from itertools import combinations
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
S = run_path(str(HERE / "sector_pairs.py"))
# Each entry gives the nonzero terms in one impossible set of answers.
# Use the margin oriented towards the actual purchase result, including a tie for no.
BARRIERS = (
    ((3697, "L", 1), (3323, "E", 8), (4093, "E", 2)),
    ((3508, "E", 1), (4294, "E", 1)),
    ((3323, "E", 1), (4294, "E", 1)),
    ((3323, "E", 7), (4093, "E", 3), (5636, "L", 1)),
    ((3699, "E", 76), (4294, "E", 93), (5638, "L", 6)),
    ((3323, "E", 9), (3697, "L", 2), (5873, "E", 11)),
    ((5401, "L", 1), (3508, "E", 5), (5873, "E", 3), (4093, "E", 1)),
)
SHARP = (6, 2, 28, 4, 6, 20, 2, 34, 6)
LEAST = (5188, 5188, 38934, 5188, 5188, 22607, 5188, 38934, 5188)


def combine(*terms):
    return tuple(sum(k * x[i] for k, x in terms) for i in range(9))


def matched_returns(m, paths, book):
    # Same first two turns and following six turns, with complete 5170
    # inputs from the independent signed-book archive.
    relay = run_path(str(HERE / "relay_pair.py"))
    panels = S["load"]("relay_pair.json.gz", relay["DIGEST"])
    assert len(panels) == 2
    for panel in panels:
        data = {h: {u: (w, t) for u, w, t in obs} for h, obs in panel}
        assert data[4947][5170] == data[5172][5170] == data[5403][5170]
        assert len(data[4947][5170][1]) == 6
        for h in (4947, 5172, 5403):
            p = paths[h]
            at = p.index(5170, 1)
            assert p[at - 1 : at + 9] == [
                5401,
                5170,
                4947,
                5170,
                4945,
                4724,
                4945,
                5166,
                4945,
                5170,
            ]
            assert sum(book[5170][3:]) + 1 == 216
            n = p[1 : at + 2].count(4947)
            assert sum(book[4947][3:]) + n == (229 if h == 4947 else 230)
            assert data[h][4947][1][n - 1][0] == 5170
    (x, z), (y, w), (yy, ww) = [
        S["gaps"](paths[h], book, 5170)[:2] for h in (4947, 5172, 5403)
    ]
    assert x == (0, 1, 0, 0, 1, 0, 0, 0, 0) and y == yy == (0, 0, 1, 0, 0, 0, 0, 1, 0)
    assert z == w == ww == (0, 0, 1, 1, 0, 1, 0, 1, 2)
    assert combine((38, y), (-43, x), (-5, z), (-1, m)) == (
        26,
        4,
        17,
        0,
        0,
        25,
        64,
        0,
        42,
    )
    edge = (0, 0, 0, 0, 33, 0, 0, 43, 0)
    assert S["dot"](m, edge) == 0

    def share(table, first):
        return Q(S["dot"](table, z), S["dot"](table, combine((1, first), (1, z))))

    assert share(edge, x) - share(edge, y) == Q(5, 76)
    assert share(SHARP, x) - share(SHARP, y) > Q(5, 76)


def clock_test(m, paths, book):
    def split(h):
        a, b, t, *_ = S["gaps"](paths[h], book, 4300)
        return combine((1, a), (1, b)), t

    u, x = split(4093)
    v, y = split(3892)
    assert u == v == (1, 1, 0, 1, 0, 0, 0, 1, 0)
    assert (sum(u), sum(x), sum(y)) == (4, 96, 106)
    assert m[3508, "E"] == (-26, -47, 16, -5, -43, -30, -64, 33, -52)
    # At each reserve, m >= 0 is the single 3508 answer. The upper bound
    # follows by comparing the two sides cell by cell. Two-cell limits
    # touching the same plane prove the three separate suprema.
    margin = m[3508, "E"]
    for h, station, end, raw, n, d, k, i, j in (
        (4947, 4720, 4, (92, 44), 115, 403, 25, 2, 5),
        (3323, 4720, 2, (40, 54), 101, 187, 11, 7, 8),
        (3323, 4300, 2, (50, 44), 372, 800, 29, 2, 8),
    ):
        gaps = S["gaps"](paths[h], book, station)
        before = combine(*[(1, r) for r in gaps[:end]])
        after = gaps[end]
        assert (sum(before), sum(after)) == raw
        assert Q(n, d) < Q(raw[1], sum(raw))
        slack = combine((n, before), (n - d, after), (-k, margin))
        assert min(slack) == 0 and max(slack) > 0 and slack[i] == slack[j] == 0
        assert margin[i] > 0 > margin[j]
        limit = [0] * 9
        limit[i], limit[j] = -margin[j], margin[i]
        assert S["dot"](margin, limit) == 0
        assert Q(
            S["dot"](after, limit), S["dot"](combine((1, before), (1, after)), limit)
        ) == Q(n, d)
    assert S["dot"](margin, SHARP) > 0
    matched_returns(margin, paths, book)
    diff = combine((46, x), (-47, y), (83, u), (-5, m[3508, "E"]))
    assert diff == (157, 121, 0, 142, 159, 0, 169, 0, 108)
    assert 46 * sum(x) - 47 * sum(y) + 83 * sum(u) == -234
    # Closest corner of the box for the inequality.
    a = Q(24, 25) + Q(1, 1100)
    b = Q(53, 55) - Q(1, 1100)
    assert 46 * a / (1 - a) - 47 * b / (1 - b) + 83 == Q(-408, 1763)
    assert [S["dot"](w, SHARP) for w in (u, x, y)] == [46, 1244, 1220]


def check():
    t = run_path(str(S["OBS"] / "three_clocks.py"))
    assert t["TESTS"] == ((0, 0, 17, -21), (65, -91, 6, 22))
    reader = t["READ"]
    panel = set(reader["experiment"]())
    assert len(panel) == 11
    raw = reader["data"]("paid_return.json.gz", reader["W"]["DIGEST"])
    assert [r for r, _ in raw] == [False, True]
    _, _, _, book = S["C"]["N"]["read"]()
    paths = {p[0]: p for p in S["load"]("common_rates.json.gz", S["C"]["DIGEST"])}
    assert len(paths) == 520 and [sum(book[u][3:]) for u in (4720, 4300)] == [329, 370]
    assert min(SHARP) > 0 and all(
        (x - y) % 3 == 0 for x, y in zip(SHARP, S["lift"](1, 0), strict=True)
    )
    for rev, trials in raw:
        obs = t["paid"](trials, rev)
        tape = reader["run"](3508, (3,), rev)[4720]
        assert [reader["slots"][4720][x - 3] for x in tape if x >= 3][:4] == [
            4509,
            4505,
            4941,
            4509,
        ]
        assert len(obs) == 43 and panel <= set(obs)
        assert all(obs[h] == "00" for h in (3508, 4947, 5172, 5403))
        m = {}
        for h, s in obs.items():
            gaps = S["gaps"](paths[h], book)[:4]
            assert len(gaps) == 4 and len(s) == 2
            for name, rule, answer in zip("EL", t["TESTS"], s, strict=True):
                sign = 1 if answer == "1" else -1
                m[h, name] = combine(
                    *[(sign * k, r) for k, r in zip(rule, gaps, strict=True)]
                )
        clock_test(m, paths, book)
        edges = []
        for group in BARRIERS[: 6 if rev else 7]:
            c = combine(*[(k, m[h, name]) for h, name, k in group])
            assert max(c) <= 0 and min(c) < 0
            edges.append({h for h, _, _ in group})
        assert edges[0].isdisjoint(edges[1])
        possible = [
            pair
            for pair in combinations(sorted(obs), 2)
            if all(e.intersection(pair) for e in edges)
        ]
        assert possible == ([(3323, 4294)] if rev else [])
        for price in [SHARP, LEAST]:

            def predict(h):
                times = [S["dot"](r, price) for r in S["gaps"](paths[h], book)[:4]]
                return "".join(str(int(S["dot"](a, times) > 0)) for a in t["TESTS"])

            misses = {h for h, s in obs.items() if predict(h) != s}
            assert misses == ({3323, 4294} if rev else {3323, 4294, 5401})
            assert not misses.intersection(panel)
        z = combine((15, m[3321, "L"]), (187, m[3508, "E"]))
        bound = Q(-sum(min(0, w) for w in z), sum(max(0, w) for w in z))
        assert bound == Q(19467, 2594) == Q(max(LEAST), min(LEAST))
        assert S["dot"](z, LEAST) == 0
        print("Reversed", rev, "best joint answers", 43 - len(misses), "of 43")
    print("3508. At least one timing fraction differs by more than 1/1100.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
