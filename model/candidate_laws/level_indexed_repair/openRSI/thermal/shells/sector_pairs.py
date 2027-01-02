"""An exposure counter from pairs of credit sectors. See SECTOR_PAIRS.md."""

from collections import Counter
from fractions import Fraction as F
from gzip import decompress
from hashlib import sha256
from itertools import permutations
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
OBS = HERE.parents[2] / "openwave/anchor_test/full_opening/exits/rhythm/second_choice"
C = run_path(str(HERE / "common_rates.py"))
A, B, W = 5170, 4720, 3892
BASIS = (
    [(3508, j) for j in range(1, 6)] + [(4509, j) for j in range(2, 5)] + [(4298, 2)]
)


def load(name, digest):
    raw = decompress((HERE / name).read_bytes())
    assert sha256(raw).hexdigest() == digest
    return json.loads(raw)


def signed_steps(p, records, links, observer=B):
    # Read the actual pair of signed postings for each handling and each transfer.
    tapes = {u: iter(bytes.fromhex(word)) for u, (_, word, _) in records.items()}
    incoming, outgoing = [None], []
    for i, u in enumerate(p):
        if i:
            incoming.append(next(tapes[u]) - 251)
        outgoing.append(next(tapes[u]) - 248)
        if i + 1 < len(p):
            assert links[u][outgoing[i]] == p[i + 1]
    assert all(next(v, None) is None for v in tapes.values())
    assert set(incoming[1:] + outgoing) <= {0, 1, 2}
    marks = [j for j, u in enumerate(p) if u == observer]

    def costs(i, j):
        c = Counter()
        for t in range(marks[i], marks[j]):
            c["handling", incoming[t], outgoing[t]] += 1
            c["transfer", outgoing[t], incoming[t + 1]] += 1
            c["turn", (outgoing[t] - links[p[t]].index(p[t - 1])) % 3] += 1
        return c

    if observer == B:
        return costs(2, 3), costs(3, 5)
    return costs(0, 2), costs(2, 3)


def relay_test(paths, book, links, records):
    c, m = 4300, 4511
    assert [sum(book[u][3:]) for u in (c, m)] == [370, 316]
    same = {h for h in records if records[h][c] == records[3892][c]}
    widths = {317: [], 319: []}
    for h in same:
        route = paths[h]
        mark = 317 + [x[0] for x in records[h][m][2]].index(c)
        i, _, j, k, _ = [i for i, x in enumerate(route) if i and x == c]
        assert route[i + 1] == m and 316 + route[1 : i + 2].count(m) == mark
        u, t = signed_steps(route, records[h], links, c)
        seq = sectors(route, book)
        for data, x, y in [(u, i, j), (t, j, k)]:
            data.update(("sectors", i, j) for i, j in zip(seq[x:y], seq[x + 1 : y + 1]))
        widths[mark].append((u, t))
        checks = [
            5 * t[key] - 17 * u[key] for key in set(t) | set(u) if key[0] == "sectors"
        ]
        if h == 3142:
            assert mark == 317
            assert sum(max(x, 0) for x in checks) == 48
            assert sum(max(-x, 0) for x in checks) == 238
            assert all(
                (5 * t["sectors", i, j] > 17 * u["sectors", i, j]) == (i == j)
                for i in range(3)
                for j in range(3)
            )
        elif mark == 317:
            assert max(checks) < 0
    assert list(map(len, widths.values())) == [5, 16]
    for kind, lo, hi in [
        ("handling", F(13, 4), 8),
        ("transfer", F(15, 4), 9),
        ("turn", 3, F(19, 2)),
        ("sectors", 5, 7),
    ]:
        for mark, items in widths.items():
            margins = []
            for u, t in items:
                diff = [
                    (lo if mark == 317 else hi) * u[key] - t[key]
                    for key in set(t) | set(u)
                    if key[0] == kind
                ]
                if mark == 319:
                    diff = [-v for v in diff]
                assert min(diff) >= 0 and max(diff) > 0
                margins.append(min(diff))
            assert min(margins) == 0
    return same


def audit(paths, book, dist, links):
    # Include the whole incoming packet before discard on both priorities.
    relay = run_path(str(HERE / "relay_pair.py"))
    data = load("relay_pair.json.gz", relay["DIGEST"])
    assert len(data) == 2 and dist[W] == 4
    assert sum(book[B][3:]) == 329 and sum(book[W][3:]) == 508
    groups = []
    for panel in data:
        records = {}
        for h, entries in panel:
            p = paths[h]
            rec = {u: (u == h, w, a) for u, w, a in entries}
            assert set(rec) == set(p)
            for u, (_, w, a) in rec.items():
                assert (
                    sum(x % 8 >= 3 for x in bytes.fromhex(w))
                    == len(a)
                    == p[1:].count(u)
                )
                assert all(len(x) == 14 for x in a)
            records[h] = rec
        assert len(records) == 43
        groups.append(relay_test(paths, book, links, records))
        x, y = records[3142], records[3699]
        p, q = signed_steps(paths[3142], x, links)
        s, t = signed_steps(paths[3699], y, links)
        assert q == t and p.keys() == s.keys() == q.keys() and len(q) == 21
        for label, upper, lower in [
            ("handling", F(5, 7), F(5, 3)),
            ("transfer", F(9, 14), F(7, 4)),
            ("turn", F(2, 3), F(7, 5)),
        ]:
            keys = [k for k in q if k[0] == label]
            assert max(F(q[k], p[k]) for k in keys) == upper
            assert min(F(q[k], s[k]) for k in keys) == lower
        changed = {u for u in x.keys() | y.keys() if x.get(u) != y.get(u)}
        assert A not in changed and len(changed) == 48
        assert min(dist[u] for u in changed) == 4
        for h, payer in [(3142, 3697), (3699, 3699)]:
            p = paths[h]
            assert 0 < p.index(W) < p.index(B)
            assert records[h][W][2][0][0] == p[p.index(W) - 1] == payer

    assert groups[0] == groups[1]
    print("4300. All 80 comparisons survive four price tables and both priorities.")


def sectors(p, book):
    # A grant starts with an issue. Only the subsequent receipts advance sectors.
    counts = Counter()
    seq = [None]
    for u in p[1:]:
        counts[u] += 1
        seq.append((sum(book[u][3:]) + counts[u]) % 3)
    return seq


def gaps(p, book, station=B):
    seq = sectors(p, book)
    cuts = [j for j, v in enumerate(p) if j and v == station]
    result = []
    for x, y in zip(cuts, cuts[1:]):
        assert (y - x) % 2 == 0 and (seq[y] - seq[x]) % 3 == 1
        c = Counter(3 * i + j for i, j in zip(seq[x:y], seq[x + 1 : y + 1]))
        result.append(tuple(c[k] for k in range(9)))
    return result


def span(rows, h, x, y):
    r = rows[h][x - 330 : y - 330]
    assert len(r) == y - x > 0
    return tuple(map(sum, zip(*r)))


def dot(x, y):
    return sum(a * b for a, b in zip(x, y, strict=True))


def lift(b, c):
    # Double the smallest positive price in each modular class.
    return tuple((2 * b * (k % 3 - k // 3) + 3 * c - 1) % 6 + 1 for k in range(9))


def eliminate(rows):
    """Rank, and determinant on square nonsingular input."""
    a = [list(map(F, r)) for r in rows]
    i, det = 0, F(1)
    for j in range(len(a[0])):
        k = next((k for k in range(i, len(a)) if a[k][j]), None)
        if k is None:
            continue
        if i != k:
            a[i], a[k] = a[k], a[i]
            det = -det
        det *= a[i][j]
        for k in range(i + 1, len(a)):
            if t := a[k][j] / a[i][j]:
                a[k] = [x - t * y for x, y in zip(a[k], a[i])]
        i += 1
    return i, det


def compare(rows, paths, book):
    p = span(rows, 3142, 332, 333)
    q = span(rows, 3142, 333, 335)
    s = span(rows, 3699, 332, 333)
    assert q == span(rows, 3699, 333, 335) == span(rows, 3508, 333, 335)
    assert p == (15, 13, 19, 15, 16, 12, 18, 14, 20)
    assert q == (5, 8, 12, 11, 7, 6, 8, 9, 8)
    assert s == (4, 4, 3, 5, 2, 2, 3, 3, 6)
    for perm in permutations(range(3)):
        keys = [3 * i + j for i in perm for j in perm]
        ratios = [F(q[k], p[k]) for k in keys]
        assert min(ratios) == F(1, 3) and max(ratios) == F(11, 15)
        assert min(F(q[k], s[k]) for k in keys) == F(5, 4)
        assert min(F(p[k], s[k]) for k in keys) == 3
    plus = [span(rows, 3508, 331, 333), span(rows, 4509, 331, 336)]
    minus = [span(rows, 4298, 331, 333), span(rows, 5632, 331, 332)]
    assert tuple(a + b - c - d for a, b, c, d in zip(*plus, *minus)) == p
    assert max(F(a + b, t) for a, b, t in zip(*minus, p)) == F(3, 4)
    print(
        "3142 and 3699. Opposite signs, shared Q vector, exact four-release reconstruction."
    )

    rank, det = eliminate([rows[h][j - 1] for h, j in BASIS])
    assert (rank, abs(det)) == (9, 2)
    for b, c, x, y in [
        (1, 0, 292, 146),
        (1, 1, 208, 101),
        (2, 0, 287, 136),
        (2, 1, 218, 121),
    ]:
        t = lift(b, c)
        assert dot(p, t) == 2 * x and dot(q, t) == 2 * y
        assert all(dot(g, t) % 6 == 2 * b for r in rows.values() for g in r)
    # An extra feature. At the sending worker, does the issue return to the payer?
    route = paths[3142]
    seq = sectors(route, book)
    cuts = [i for i, u in enumerate(route) if u == B]

    def count(i, j):
        return sum(
            seq[t : t + 2] == [2, 1] and route[t - 1] == route[t + 1]
            for t in range(cuts[i], cuts[j])
        )

    assert (count(2, 3), count(3, 5)) == (1, 3)
    assert (292 + 75, 146 + 3 * 75) == (367, 371)
    print("Index two, four sharp lifts, all 520 releases and the return control.")


def compatibility(paths, rows, dist):
    x, y = [], []
    for h in (3508, 4726, 4947):
        x.extend(rows[h])
        levels = list(C["readings"](paths[h], B, dist).values())
        y.extend(tuple(b - a for a, b in zip(i, j)) for i, j in zip(levels, levels[1:]))
    assert len(x) == len(y) == 17 and max(dist.values()) <= 100
    assert all(sum(i) == j[-1] for i, j in zip(x, y))
    assert [eliminate(t)[0] for t in (x, y, [i + j for i, j in zip(x, y)])] == [
        9,
        6,
        14,
    ]
    assert [sum(i) for i in rows[3508][:2]] == [10, 30]
    print("17 common intervals. Sector rank 9, radial rank 6, joined rank 14.")


def paid(rows):
    t = run_path(str(OBS / "three_clocks.py"))
    reader = t["READ"]
    panel = set(reader["experiment"]())
    assert len(panel) == 11 and not panel.intersection(
        [3508, 4509, 4298, 5632, 4726, 4947]
    )
    raw = reader["data"]("paid_return.json.gz", reader["W"]["DIGEST"])
    assert [r for r, _ in raw] == [False, True]
    for rev, trials in raw:
        outcomes = t["paid"](trials, rev)
        assert len(outcomes) == 43
        for c in (0, 1):

            def forecast(h):
                g = [dot(v, lift(1, c)) for v in rows[h][:4]]
                return "".join(str(int(dot(a, g) > 0)) for a in t["TESTS"])

            good = {h for h, a in outcomes.items() if forecast(h) == a}
            assert forecast(3323) == "10" and outcomes[3323] == "00"
            assert len(panel & good) == (7 if c else 11)
            assert len(good - panel) == (25 - int(rev) if c else 26 + int(rev))
            print(
                "Reversed",
                rev,
                "half-period",
                c,
                "correct",
                len(panel & good),
                len(good - panel),
            )


def check():
    sink, links, hand, book = C["N"]["read"]()
    paths = run_path(str(HERE / "acquire_common_rates.py"))["selection"](
        links, hand, book, sink
    )
    assert list(paths.values()) == load("common_rates.json.gz", C["DIGEST"])
    assert len(paths) == 520
    dist = C["distances"](links, B)
    audit(paths, book, dist, links)
    rows = {h: gaps(p, book) for h, p in paths.items()}
    assert sum(map(len, rows.values())) == 1182
    compare(rows, paths, book)
    compatibility(paths, rows, dist)
    paid(rows)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
