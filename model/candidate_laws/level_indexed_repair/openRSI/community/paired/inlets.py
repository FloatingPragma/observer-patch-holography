"""Which inlets sample the entire joint table of eight observers?"""

from collections import Counter
from fractions import Fraction
from itertools import chain
from math import lcm
from operator import itemgetter
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
P = run_path(str(HERE / "predict.py"))
R = P["ORBITS"]
V = tuple(range(12))
CORE = (0, 1, 2, 3, 6, 7, 8, 9)
FORKS = ((2, 4, 5), (9, 10, 11))
PERIODS = (865, 865, 6055, 6055, 18165, 18165, 12110, 12110, 1730, 12110, 36330, 36330)


def periods(d):
    rows = [
        [Fraction(3 * (u == v) - (v in d[u])) for v in V]
        + [Fraction(u == v) for v in V]
        for u in V
    ]
    for j in V:
        pivot = rows[j][j]
        rows[j] = [x / pivot for x in rows[j]]
        for k in V:
            if j != k:
                rows[k] = [
                    x - rows[k][j] * y for x, y in zip(rows[k], rows[j], strict=True)
                ]
    assert all(rows[u][v] == (u == v) and rows[u][12 + v] > 0 for u in V for v in V)
    return tuple(lcm(*(r[j + 12].denominator for r in rows)) for j in V)


def residues(d):
    rules = []
    for p, a, b in FORKS:
        phi = []
        total = 0
        for v in d[p]:
            total += (v == a) - (v == b)
            phi.append(total)
        assert total == 0
        rules.append((p, a, b, phi))
    return rules


def label(s, rules):
    return tuple((s[a] - s[b] - phi[s[p]]) % 3 for p, a, b, phi in rules)


def reference(d, stations):
    return Counter(map(itemgetter(*stations), R["openings"](d)))


def verify_table(tour, stations, expected):
    counts = Counter(map(itemgetter(*stations), tour))
    assert counts.keys() == expected.keys()
    assert all(n * 108990 == len(tour) * expected[k] for k, n in counts.items())


def classify(d):
    assert periods(d) == PERIODS
    rules = residues(d)
    openings = R["openings"](d)
    eight = reference(d, CORE)
    ten = reference(d, CORE + (10, 11))
    assert Fraction(7237, 12110).denominator == 12110
    assert sum(d[3][s[3]] == 8 or d[8][s[8]] == 3 for s in openings) == 9 * 7237
    assert len(openings) == 108990
    extended = {
        j: len(set(map(itemgetter(*CORE, j), openings))) for j in (4, 5, 10, 11)
    }
    for source, length in enumerate(PERIODS):
        left = openings.copy()
        keep = rules[:1] if source in (10, 11) else rules
        labels = set()
        success = source in (6, 7, 9, 10, 11)
        assert success == (length % 12110 == 0)
        while left:
            start = s = next(iter(left))
            tour = []
            for _ in range(length):
                left.remove(s)
                tour.append(s)
                s = R["advance"](d, s, source)
            assert s == start
            if not success:
                continue
            key = label(start, keep)
            assert key not in labels and all(label(v, keep) == key for v in tour)
            labels.add(key)
            verify_table(tour, CORE, eight)
            if source in (10, 11):
                verify_table(tour, CORE + (10, 11), ten)
            # One more leaf at a conserved fork changes the support.
            for extra in chain.from_iterable((a, b) for _, a, b, _ in keep):
                view = itemgetter(*CORE, extra)
                assert len(set(map(view, tour))) < extended[extra]
        if success:
            assert len(labels) * length == 108990
    print("Joint eight- and ten-observer tables", len(eight), len(ten))


def fresh(f):
    from gzip import decompress
    import json

    rows = json.loads(decompress((HERE / "inlets.gz").read_bytes()))
    assert len(rows) == 4 and {(r["inlet"], r["priority"]) for r in rows} == {
        (u, t) for u in (6, 10) for t in (False, True)
    }
    for row in rows:
        u = row["inlet"]
        assert (row["level"], row["seed"]) == (2, 1492)
        assert row["stock"] == [1] * 15 + [1 + {6: 900000, 10: 2000000}[u]]
        assert row["sites"][:12] == [38, 37, 35, 33, 56, 100, 0, 7, 96, 129, 64, 134]
        n = PERIODS[u]
        chart, slots = f["R"]["contacts"](row, u)
        assert all((v == 16 or v < 12 or i == u) for i in V for v in chart[i])
        tape = bytes.fromhex(row["words"][u])
        entries = tape.count(slots[u][12])
        assert entries == {6: 19791, 10: 42738}[u] and entries >= 512 + n
        stations = CORE if u == 6 else CORE + (10, 11)
        d = [[v if v < 12 else -1 for v in t] for t in chart[:12]]
        expected = reference(d, stations)
        tour, actual, _ = f["window"](row, u, n)
        assert actual == d
        verify_table(tour, stations, expected)
        assert f["balances"](d, tour) == tuple(
            a * (n // 12110) for a in (3662, 5493, 2955, 0, 0, 0, 0, 0)
        )

        print(u, row["priority"], entries, n, len(expected))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    F = run_path(str(HERE / "free.py"))
    for row in F["read"]("books"):
        if row["kind"] == "work" and not row["priority"]:
            doors, _ = P["R"]["contacts"](row)
            print("Level", row["level"])
            classify([[v if v < 12 else -1 for v in t] for t in doors])
    fresh(F)
