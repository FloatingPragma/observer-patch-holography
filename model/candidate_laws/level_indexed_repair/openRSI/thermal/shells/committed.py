"""Read 23's signed pairs at completed local updates. See COMMITTED.md."""

from itertools import combinations, product
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
EXT = run_path(str(HERE / "external.py"))
W, books, past = EXT["W"], EXT["books"], EXT["past"]
read = W["R"]["read"]
CUTS = {None: "O", 25: "E", 26: "E", 27: "M", 28: "M", 29: "L"}
INDEX = {
    "O": (31, 32, 33, 34, 35, 36, 38, 40, 42, 44),
    "E": (31, 32, 33, 34, 36, 38, 40, 42, 43, 44),
    "M": (31, 32, 33, 34, 35, 36, 39, 42, 43, 44),
    "L": (31, 32, 33, 34, 35, 36, 38, 40, 42, 44),
}
CODE = {
    "O": "ABCDEFGHIJCDEFGHE",
    "E": "ABCDIJGKABCDEFGHI",
    "M": "ABCDEFIKABCDEFGHI",
    "L": "ABCDEFGHIJCDEFGHI",
}


def trial(o, rev, x, y, cut, limit=2000):
    """Compare sign changes with the ends of active local half-services."""
    r = W["Replay"](o, rev, 21, x, 38, y)
    ends = []
    for i in range(1, limit + 1):
        if not any(r.stock.values()):
            break
        if cut == i - 1:
            assert len(r.words[40]) == 12
            r.stock[40] += 1
        first = len(r.words[23])
        r.step()
        final = len(r.words[23])
        if final > first:
            ends.append(final)
        if i <= 39:
            assert len(ends) == i and all(r.full.values())
            if i == 32:
                assert r.peak == {21: 25, 38: 27 if CUTS[cut] in "OL" else 26}
            if i == 39:
                assert r.peak == {21: 30, 38: 33}
    assert limit == 39 or not any(r.stock.values())
    w = books(r)
    h = w[23]
    assert all(h)
    assert ends == [
        j for j in range(1, len(h) + 1) if j == len(h) or (h[j - 1] > 0) != (h[j] > 0)
    ]
    t = tuple(ends[22:39])
    assert t[:10] == INDEX[CUTS[cut]]
    assert t[10:] == (45, 46, 47, 48, 50, 52, 53 if cut is None else 54)
    pairs = tuple(tuple(h[i - 2 : i]) for i in t)
    labels = [
        (-38, 38),
        (38, -40),
        (-40, 38),
        (38, -10),
        (-10, 38),
        (38, -38),
        (38, 10) if rev else (10, 38),
        (-40, -10),
        (40, 38) if rev else (38, 40),
        (-38, -40),
        (-10, -38),
    ]
    assert pairs == tuple(
        labels[ord(c) - ord("A")]
        for c in ("ABCDEFGKABCDEFGHI" if rev and CUTS[cut] == "M" else CODE[CUTS[cut]])
    )
    counts = [h[:k].count(40) for k in t[:10]]
    split = {"O": 8, "E": 4, "M": 6, "L": 8}[CUTS[cut]]
    assert counts == [2] * split + [3] * (10 - split)
    marked = tuple(zip(pairs[:10], (n % 2 for n in counts), strict=True))
    return r, w, t, pairs, marked


def first(x, y):
    if x == y:
        return None
    return next(
        (k for k, (i, j) in enumerate(zip(x, y), 1) if i != j), min(len(x), len(y)) + 1
    )


def compare(rows):
    for a, b, at, agree, num40 in (
        ("E", "M", 27, 26, 8),
        ("M", "L", 29, 28, 8),
        ("O", "L", 39, 38, 14),
    ):
        r, w, t, p, _ = rows[a]
        _, v, s, h, _ = rows[b]
        assert first(t, s) == at - 22
        assert first(p, h) == at - 22 + (at == 29 and r.rev)
        common = past(w, t[agree - 23])
        assert common == past(v, s[agree - 23]) and len(common[40]) == num40
        assert past(w, t[at - 23]) != past(v, s[at - 23])
    for a, b, k40, k19, kmark in (
        ("E", "M", None, None, None),
        ("M", "L", 13, 8, None),
        ("O", "L", 15, 10, 10),
        ("O", "E", 13, 8, 10),
        ("O", "M", 13, 8, 10),
    ):
        r, w, *_ = rows[a]
        q, v, *_ = rows[b]
        assert w[19] == v[19] and first(w[40], v[40]) == k40
        assert first(r.raw[0], q.raw[0]) == k19
        assert first(r.raw[1], q.raw[1]) == kmark
    assert rows["O"][0].raw[0][7:10] == [129, 129, 129]
    assert rows["L"][0].raw[0][7:10] == [129, 129, 131]
    assert rows["E"][0].raw[0][7:10] == [128, 128, 131]
    assert rows["O"][0].raw[1][9] == 129 and rows["L"][0].raw[1][9] == 126
    return {k: (r.raw, w[19], w[40]) for k, (r, w, *_) in rows.items()}


def distinguish(observed, marked):
    for n in (8, 10, 16, 17):
        words = {k: w[:n] for k, w in observed.items()}
        assert len(set(words.values())) == (8 if n == 17 else 6)
        for (arm, _), w in words.items():
            gaps = {j for j in range(1, n) if w[j:] == w[:-j]}
            assert gaps == ({8} if n == 10 and arm in "EM" else set())
            if n == 10:
                assert {
                    (i, j) for i, j in combinations(range(n), 2) if w[i] == w[j]
                } == ({(0, 8), (1, 9)} if arm in "EM" else set())

        def count(ix):
            return len({tuple(w[j - 23] for j in ix) for w in words.values()})

        total = len(set(words.values()))
        assert max(map(count, combinations(range(23, 23 + n), 2))) < total
        assert count((27, 31, 39) if n == 17 else (27, 29, 30)) == total
        # All cross-arm nonempty suffix-prefix coincidences at nonzero shift.
        for (a, r), (b, s) in product(words, repeat=2):
            allowed = {d for d in range(1, n) if words[a, r][d:] == words[b, s][:-d]}
            possible = n == 10 or (n >= 16 and b in "OL" and r == s)
            assert allowed == ({8} if possible and a in "EM" else set())
    for (arm, rev), w in observed.items():
        period = 10 if arm in "OL" else 8
        expected = {"O": 33, "L": 33, "E": 35, "M": 37 + int(rev)}[arm]
        assert (
            next(23 + i for i in range(period, 17) if w[i] != w[i - period]) == expected
        )
    by29 = {(INDEX[a][6], w[6]) for (a, r), w in observed.items()}
    assert len(by29) == 6
    assert len({(INDEX[a][6], w[6], w[16]) for (a, r), w in observed.items()}) == 8
    assert all(len(set(w)) == 10 for w in marked.values())
    assert len(set(map(frozenset, marked.values()))) == 6
    assert len({(w[4], w[6]) for w in marked.values()}) == 6
    assert all(len({w[j] for w in marked.values()}) < 6 for j in range(10))
    for x, y in product(marked.values(), repeat=2):
        assert all(x[d:] != y[:-d] for d in range(1, 10))


def check():
    old = read(HERE / "warning.json.gz", W["DIGEST"])
    new = read(HERE / "external.json.gz", EXT["DIGEST"])
    assert [row[0] for row in old] == [
        [rev, 0, 0, 1, 113, 118] for rev in (False, True)
    ]
    observed = {}
    marked = {}
    endpoints = {}
    for (key, o, *archive), (key2, o2, *external) in zip(old, new, strict=True):
        assert key == key2 and o == o2
        rev = key[0]
        for n in (40, 60):
            rows = {}
            for cut, a in CUTS.items():
                row = trial(o, rev, n, n, cut)
                r, _, _, p, tagged = row
                if cut is None:
                    assert [[21, n, 38, n], *r.report()] in archive
                else:
                    assert any(
                        k == n and c == cut and (words, raw) == r.report()
                        for k, c, _, words, raw in external
                    )
                assert observed.setdefault((a, rev), p) == p
                if a in rows:
                    assert rows[a][0].report() == r.report()
                rows[a] = row
                assert marked.setdefault((a, rev), tagged) == tagged
            end = compare(rows)
            assert endpoints.setdefault(n, end) == end
        for cut, a in CUTS.items():
            assert trial(o, rev, 30, 33, cut, 39)[3:] == (
                observed[a, rev],
                marked[a, rev],
            )
    distinguish(observed, marked)
    print(
        "24 native trials. Six words through end 32, eight through 39. One extra bit separates all ten stops."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
