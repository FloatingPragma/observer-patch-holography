"""One unit at 10. Compare the eight native books and both carried receipt marks."""

from copy import deepcopy
from graphlib import TopologicalSorter
from itertools import combinations_with_replacement, product
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
W = run_path(str(HERE / "warning.py"))
D = W["D"]
T = run_path(str(HERE / "trit.py"))
P = T["P"]
DIGEST = "d9459d456c0361c3fd34b53035068674a92f00b36cc7f4c1b73733c11b4b2d0d"


def archive():
    return W["R"]["read"](HERE / "extra_ten.json.gz", DIGEST)


def read():
    return archive()[0]


SIZES = (40, 60, 80, 100, 120)
PROBES = (
    (10,),
    (23, 10),
    (19, 8, 10, 10),
    (19, 21, 21, 23, 10),
    (19,) * 27,
    (40,) * 17,
)


def start(opening, rev, n, extra):
    r = W["Replay"](opening, rev, 21, n, 38, n)
    # Only 21 and 38 are tested for full spending in the recurrence.
    r.stock[10] += extra
    return r


def endpoints(r):
    return [(bytes(r.words[u]), raw) for u, raw in zip((19, 40), r.raw, strict=True)]


def cycle(opening, rev):
    for extra in (0, 1):
        a = start(opening, rev, 13, extra).run(13)
        b = start(opening, rev, 33, extra).run(39)
        assert all(a.full.values()) and all(b.full.values())
        assert tuple(a.peak.values()) == (10, 13) and tuple(b.peak.values()) == (30, 33)
        assert (a.lane, a.hand, a.stock) == (b.lane, b.hand, b.stock)
        assert all([k + 6 for k in a.known[u]] == b.known[u] for u in D)
        for r, k in ((a, 1), (b, 3)):
            assert list(map(len, r.raw)) == [3 * k, 3 * k]
            assert len(r.words[19]) == len(r.words[40]) == 6 * k
            W["exact_prefix"](r, "0000")
            assert (r.words[23][11] >= 3) == bool(extra)
            assert r.words[23].index(0, 8) == 14 - extra


def classify(a, b, n):
    (la, lm), (ra, rm) = endpoints(a)
    (lb, ln), (rb, rn) = endpoints(b)
    assert la == lb
    residue = n % 20
    if residue in (3, 4, 11, 12, 17, 18):
        assert lm == ln and rb[:-2] == ra and rn[:-1] == rm
        assert rb[-2] == 3 and rb[-1] < 3
    elif residue in (6, 7) and n >= 26:
        assert ra == rb and rm == rn and ln == lm[:-1] + [lm[-1] + 3]
    elif residue == 8:
        assert ra == rb and lm == ln and rn == rm[:-1] + [rm[-1] + 3]
    else:
        assert ra == rb and lm == ln and rm == rn


def first(x, y):
    return next(((i, u, v) for i, (u, v) in enumerate(zip(x, y), 1) if u != v), None)


def compare_books(a, b):
    rev = a.rev
    plain, extra = [P["decode"](r.report()[0], rev) for r in (a, b)]
    assert {u for u in D if a.words[u] == b.words[u]} == {19, 21, 40}
    assert a.raw == b.raw
    expected = {
        8: (6, -3, 3) if rev else (5, 21, 3),
        38: (57, 21, 23) if rev else (58, 0, 23),
        23: (12, -38, 10) if rev else (11, 38, 10),
        10: (1, 23, 0),
        3: (1, 8, 10),
    }
    for u in D:
        assert first(plain[u], extra[u]) == expected.get(u)
        if u in expected:
            diff = first(a.words[u], b.words[u])
            assert diff and diff[0] == expected[u][0]
        assert len(extra[u]) - len(plain[u]) == int(u == 10)
    for u, j in ((8, 6), (38, 58), (23, 12), (10, 1), (3, 10)):
        diff = first([x > 0 for x in plain[u]], [x > 0 for x in extra[u]])
        assert diff and diff[0] == j
    for e, books in enumerate((plain, extra)):
        assert (
            sum(v > 0 for v in books[23][: 12 + e]) == 6 + e
            and books[23][11 + e] == -38
        )
        # Largest signed entry of 23 in the past, computed by matching payments.
        arcs = T["predecessors"](books)
        marks = {}
        for u, i in TopologicalSorter(arcs).static_order():
            marks[u, i] = (
                i if u == 23 else max((marks[p] for p in arcs[u, i]), default=0)
            )
        assert [marks[40, j] for j in (1, 3, 5)] == [2, 8, 15 - e]
        assert [marks[19, j] for j in (1, 3, 5, 7)] == [0, 6, 6, 18 - 2 * e]


def purchase(r, menu, audit=False):
    q = deepcopy(r)
    for u in menu:
        q.stock[u] += 1
    q.finish()
    if audit:
        W["F"]["audit"](q.report()[0], q.rev, q.local())
    words = [q.words[u][len(r.words[u]) :].hex() for u in D]
    raw = [y[len(x) :] for x, y in zip(r.raw, q.raw, strict=True)]
    return words, raw


def responses(pair, menu):
    out = []
    for r in pair:
        words, raw = purchase(r, menu)
        out.append(
            [
                (bytes.fromhex(words[j]), row)
                for j, row in zip((0, -1), raw, strict=True)
            ]
        )
    return out


def check_probes(pair):
    n = len(pair[0].raw[0])
    lo = 120 + n
    assert all([row[-1] for row in r.raw] == [lo, lo - 3] for r in pair)
    for i, menu in enumerate(PROBES):
        a, b = responses(pair, menu)
        if i == 0:
            assert a[0] == (b"", []) and b[0] == (bytes([3, 1]), [lo]) and a[1] == b[1]
        if i in (1, 2, 3):
            assert [w for w, _ in a] == [w for w, _ in b]
            assert a[0][1] == [lo + 3 * (i != 2)] and b[0][1] == [lo]
            tail = [lo] if i == 3 else []
            assert a[1][1] == tail + [lo + 2 * (i != 1)] and b[1][1] == tail + [lo]
        if i >= 4:
            side = i - 4
            left, right = a[side], b[side]
            assert left[1] == right[1]
            assert first(left[0], right[0]) == ((35, 1, 3) if not side else (21, 2, 3))


def minimal(pair):
    # A difference has to occur while both books have that entry or mark.
    def separates(a, b):
        return first(a[0], b[0]) is not None or first(a[1], b[1]) is not None

    for k in range(1, 5):
        for menu in combinations_with_replacement(D, k):
            a, b = responses(pair, menu)
            left, right = [separates(x, y) for x, y in zip(a, b, strict=True)]
            assert not (left and right)
            assert not left or k >= 2
            assert not right or k >= 4
    for i, (u, limit) in enumerate(((19, 27), (40, 17))):
        for k in range(1, limit):
            a, b = responses(pair, (u,) * k)
            assert not separates(a[i], b[i])


def check():
    primary, probes = archive()
    earlier = W["R"]["read"](HERE / "warning.json.gz", W["DIGEST"])
    assert [t[0] for t in primary] == [
        [rev, 0, 0, 1, 113, 118] for rev in (False, True)
    ]
    for row, suffix, original in zip(primary, probes, earlier, strict=True):
        key, opening, *cases = row
        assert key == suffix[0] and row[:2] == original[:2]
        rev = key[0]
        cycle(opening, rev)
        for n in range(1, 33):
            pair = [start(opening, rev, n, e).finish() for e in (0, 1)]
            classify(*pair, n)
            if n == 20:
                assert all(list(map(len, r.raw)) == [6, 6] for r in pair)
                check_probes(pair)
                minimal(pair)
        runs = {}
        for (menu, words, raw), (n, e) in zip(
            cases, product(SIZES, (0, 1)), strict=True
        ):
            assert menu == [21, n, 38, n, 10, e]
            if n <= 80 and not e:
                assert [menu[:4], words, raw] in original[2:]
            r = start(opening, rev, n, e).finish()
            assert r.report() == (words, raw)
            W["F"]["audit"](words, rev, r.local())
            assert list(map(len, raw)) == [3 * n // 10] * 2
            runs[n, e] = r
        for n in SIZES:
            pair = [runs[n, e] for e in (0, 1)]
            compare_books(*pair)
            check_probes(pair)
        for row, (n, e, menu) in zip(
            suffix[1:], product(SIZES, (0, 1), PROBES), strict=True
        ):
            assert row[:3] == [n, e, list(menu)]
            assert purchase(runs[n, e], menu, audit=True) == tuple(row[3:])
        print("reversed", rev, "10 native purchases and 60 continuations agree")
    print(
        "Least grants for changes at shared entries at 19, 40, both, "
        "self-funded 19, self-funded 40 are 2, 4, 5, 27, 17."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    check()
