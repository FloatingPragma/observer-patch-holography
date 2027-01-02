"""Translate three observers' receipts and check the two paid answers. See THREE_CLOCKS.md."""

from collections import Counter, defaultdict
from fractions import Fraction
from gzip import decompress
from hashlib import sha256
from itertools import combinations, product
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
READ = run_path(str(HERE / "read.py"))
SHELLS = READ["SHELLS"]
RATES = run_path(str(SHELLS / "common_rates.py"))
A, B, C = 5170, 4720, 4300
STATIONS = (A, B, C)
WIDTH = 101
PAIR = ({10: 53}, {1: 110, 9: 31, 10: 8}, {4: 6, 7: 39, 8: 16})
JOINT = ({11: 24}, {4: 4, 7: 1, 9: 12, 10: 5, 11: 3}, {5: 8, 8: 21})
SHARED = ({5: 1, 6: 1, 17: 5},) * 3
TESTS = ((0, 0, 17, -21), (65, -91, 6, 22))

# Positive multipliers, release addresses and directed comparisons of receipt
# positions. The positions identify records. No difference of positions is a date.
PAIR_NINE = [
    (124141, 3142, ((68, 72), (206, 210))),
    (52628, 3508, ((50, 54), (86, 90))),
    (26294, 4716, ((56, 62), (360, 386))),
    (61636, 4941, ((261, 267), (87, 93))),
    (10342, 5162, ((22, 28), (36, 44))),
    (19060, 5397, ((243, 257), (35, 41))),
]
JOINT_TEN = [
    (1851413, 3142, ((68, 72), (206, 210))),
    (457512, 3323, ((57, 61), (107, 111))),
    (1543942, 3508, ((50, 54), (86, 90))),
    (576214, 4716, ((56, 62), (360, 386))),
    (626836, 4941, ((261, 267), (87, 93))),
    (172682, 4941, ((247, 255), (87, 93), (29, 37))),
    (539477, 5166, ((244, 252), (84, 90), (134, 140))),
]
SHARED_SIXTEEN = [
    (85, 3142, ((68, 72), (206, 210))),
    (7, 3321, ((63, 69), (361, 393))),
    (2, 4941, ((261, 267), (87, 93))),
    (6, 5393, ((27, 33), (187, 195))),
]
LONGER = [
    (90684, 3321, ((63, 69), (361, 393))),
    (585501, 3323, ((179, 185), (27, 39))),
    (242506, 3323, ((57, 61), (107, 111))),
    (489004, 4716, ((56, 62), (360, 386))),
    (73876, 5166, ((244, 252), (84, 90), (34, 40))),
]
SHORTER = [
    (1033, 4095, ((145, 149), (1, 5))),
    (4839, 4716, ((56, 62), (360, 386))),
    (671, 4941, ((261, 267), (87, 93))),
]


def source():
    raw = decompress((SHELLS / "common_rates.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == RATES["DIGEST"]
    sink, links, hand, book = RATES["N"]["read"]()
    paths = run_path(str(SHELLS / "acquire_common_rates.py"))["selection"](
        links, hand, book, sink
    )
    assert list(paths.values()) == json.loads(raw)
    assert len(paths) == 520 and sum(map(len, paths.values())) == 229132
    assert sum(C in p[1:] for p in paths.values()) == 505
    ds = [RATES["distances"](links, u) for u in STATIONS]
    assert [max(d.values()) for d in ds] == [100, 98, 96]
    return {
        h: tuple(RATES["readings"](p, u, d) for u, d in zip(STATIONS, ds))
        for h, p in paths.items()
    }


def cycles(books, separate):
    # Filtering before taking neighbours matters for the independent pair test.
    result = {}
    groups = list(combinations(range(3), 2)) if separate else [(0, 1, 2)]
    for h, rows in books.items():
        for group in groups:
            events = sorted((i, u) for u in group for i in rows[u])
            adj = defaultdict(list)
            for (i, u), (j, v) in zip(events, events[1:]):
                if u != v:
                    adj[u, v].append((i, j))
            loops = list(combinations(group, 2))
            if len(group) == 3:
                loops.extend([(0, 1, 2), (0, 2, 1)])
            for loop in loops:
                arcs = list(zip(loop, loop[1:] + loop[:1]))
                for edges in product(*(adj[arc] for arc in arcs)):
                    vec = [[0] * WIDTH for _ in range(3)]
                    for (u, v), (i, j) in zip(arcs, edges):
                        for k in range(WIDTH):
                            vec[u][k] -= rows[u][i][k]
                            vec[v][k] += rows[v][j][k]
                    assert (h, edges) not in result
                    result[h, edges] = vec
    return result


def slack(vec, rates):
    return sum(
        row[d] * w for row, weights in zip(vec, rates) for d, w in weights.items()
    )


def translate(books, rates, separate):
    # Four times the integer readings leave room for a unit of strict margin
    # on every edge. Relax the offset inequalities from a virtual zero source.
    groups = list(combinations(range(3), 2)) if separate else [(0, 1, 2)]
    for rows in books.values():
        for group in groups:
            events = sorted(
                (i, u, 4 * sum(v[d] * w for d, w in rates[u].items()))
                for u in group
                for i, v in rows[u].items()
            )
            offsets = [0] * 3
            for _ in range(len(group) - 1):
                for (_, u, x), (_, v, y) in zip(events, events[1:]):
                    offsets[u] = min(offsets[u], offsets[v] + y - x - 1)
            dates = [x + offsets[u] for _, u, x in events]
            assert all(a < b for a, b in zip(dates, dates[1:]))


def prove(cs, cert, reach, shared=False, target=None, omit=()):
    # Each row in the sum is strictly positive. Check that the sum is at
    # most target coefficient by coefficient, for all nonnegative rates.
    total = [[0] * WIDTH for _ in STATIONS]
    assert cert
    for w, h, arcs in cert:
        assert w > 0 and h not in omit
        vec = cs[h, tuple(map(tuple, arcs))]
        for t, row in zip(total, vec):
            for d, v in enumerate(row):
                t[d] += w * v
    if target is not None:
        for d, v in enumerate(target):
            total[1][d] -= v
    if shared:
        total = [list(map(sum, zip(*total)))]
    assert max(max(row[: reach + 1]) for row in total) <= 0


def gaps(rows):
    values = list(rows[1].values())
    return [tuple(y - x for x, y in zip(a, b)) for a, b in zip(values, values[1:])]


def dot(x, y):
    return sum(a * b for a, b in zip(x, y, strict=True))


def interval_test(books, cs):
    g = gaps(books[3142])
    p = g[2]
    q = [x + y for x, y in zip(g[3], g[4])]
    prove(
        cs, LONGER, 11, target=[1521681 * (y - x) for x, y in zip(p, q)], omit=(3142,)
    )
    prove(
        cs,
        SHORTER,
        17,
        True,
        [623 * (4 * x - 5 * y) for x, y in zip(p, q)],
        omit=(3142,),
    )

    def ratio(profile):
        return Fraction(*(sum(v[d] * w for d, w in profile[1].items()) for v in (q, p)))

    assert ratio(JOINT) == Fraction(887, 782) and ratio(SHARED) == Fraction(506, 745)
    print("4720 Q/P on 3142", ratio(JOINT), ratio(SHARED))


def forecast(rows, rates):
    values = [sum(g[d] * w for d, w in rates[1].items()) for g in gaps(rows)[:4]]
    return "".join(str(int(dot(t, values) > 0)) for t in TESTS)


def paid(trials, reverse):
    # Read both answers directly from the signed native archives.
    by_home = defaultdict(dict)
    for h, j, n, _, suffix in trials:
        if j not in (2, 4) or n != 1:
            continue
        tape = bytes.fromhex(dict(suffix)[B])
        assert all(x // 8 == 31 for x in tape)
        w = bytes((x % 8 if x % 8 < 3 or not reverse else 8 - x % 8) for x in tape)
        assert w == READ["run"](h, (2 * j - 1,), reverse)[B]
        payers = [READ["slots"][B][x - 3] for x in w if x >= 3]
        by_home[h][j] = str(int(payers[3] == 4505 if j == 2 else payers[4] == 4941))
    return {h: t[2] + t[4] for h, t in by_home.items()}


def predictions(books, cs):
    panel = set(READ["experiment"]())
    assert len(panel) == 11
    evidence = json.loads((HERE / "clock_bounds.json").read_text())
    assert set(evidence) == {f"{h}-{bit}" for h in panel for bit in range(2)}
    comparisons = READ["data"]("paid_return.json.gz", READ["W"]["DIGEST"])
    assert [r for r, _ in comparisons] == [False, True]
    for rev, trials in comparisons:
        outcomes = paid(trials, rev)
        assert set(outcomes) == {h for h, rows in books.items() if len(rows[1]) >= 6}
        assert len(outcomes) == 43
        for h in panel:
            cols = list(zip(*gaps(books[h])[:4]))
            for bit, t in enumerate(TESTS):
                factor, cert = evidence[f"{h}-{bit}"]
                sign = 1 if outcomes[h][bit] == "1" else -1
                assert factor > 0
                robust = [100 * sign * x - 3 * abs(x) for x in t]
                prove(
                    cs,
                    cert,
                    100,
                    target=[factor * dot(robust, v) for v in cols],
                    omit=panel,
                )
        for rates in (JOINT, SHARED):
            success = {
                h
                for h, answer in outcomes.items()
                if forecast(books[h], rates) == answer
            }
            assert panel <= success and len(success - panel) == 26 + int(rev)
            assert forecast(books[3323], rates) == "10" and outcomes[3323] == "00"
        assert sum(forecast(books[h], ({0: 1},) * 3) == outcomes[h] for h in panel) == 1
        print(
            "Reverse priority",
            rev,
            "matched 11/11, other releases",
            len(success - panel),
            "/ 32",
        )


def check():
    books = source()
    pairs = cycles(books, True)
    cs = cycles(books, False)
    assert len(pairs) == 1591 and Counter(len(e) for h, e in cs) == {2: 1120, 3: 80}
    for table, rates, margin, separate in [
        (pairs, PAIR, 25, True),
        (cs, JOINT, 3, False),
        (cs, SHARED, 4, False),
    ]:
        assert min(slack(vec, rates) for vec in table.values()) == margin
        translate(books, rates, separate)
    assert slack(cs[4941, ((247, 255), (87, 93), (29, 37))], PAIR) == -426
    prove(pairs, PAIR_NINE, 9)
    prove(cs, JOINT_TEN, 10)
    prove(cs, SHARED_SIXTEEN, 16, True)
    for d, minimum in [(15, -4), (17, 0), (18, 5)]:
        assert min(slack(vec, ({d: 1},) * 3) for vec in cs.values()) == minimum
    print(
        "520 releases, 1591 pair cycles, 1200 joint cycles. Minimum radii 10, 11, 17."
    )
    interval_test(books, cs)
    predictions(books, cs)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
