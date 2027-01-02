"""Predict which relay branches can support 40's fresh marks. See INCIDENCE.md."""

from bisect import bisect_right
from collections import Counter
from itertools import pairwise
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
B = run_path(str(HERE / "bypass.py"))
P = run_path(str(HERE / "prefix_offsets.py"))
W = run_path(str(HERE / "wide.py"))
DECODE = B["B"]["P"]["decode"]
CLIP = W["W"]["F"]["clip"]
BOTH = (10, 38)
WIDE = {
    0: {(38,): 24},
    260: {(38,): 13, BOTH: 51},
    520: {BOTH: 102},
    780: {BOTH: 86},
    1040: {BOTH: 72},
}


def receiver(reports):
    """One-based rise bits from just 40. Zero marks the announced opening."""
    marks = [0] + [max(0, x - 121) for x in reports]
    return marks, [False] + [x < y for x, y in pairwise(marks)]


def predict(h, j):
    def rose(k):
        return 0 < j + k < len(h) and h[j + k]

    if rose(2) or rose(4) or rose(7) or j + 4 >= len(h):
        return BOTH
    return (10,) if rose(-4) and rose(-2) else (38,)


def branch(book, path):
    # Directed issue ordinal equals the matching intake ordinal.
    positions = []
    for u, v in pairwise(path):
        sent = [k for k, x in enumerate(book[u]) if x == -v]
        received = [k for k, x in enumerate(book[v]) if x == u]
        assert len(sent) == len(received)
        positions.append((sent, received))

    def earliest(k):
        for sent, received in positions:
            index = bisect_right(sent, k)
            if index == len(sent):
                return len(book[40]) // 2 + 1
            k = received[index]
        assert k % 2 == 0
        return k // 2 + 1

    return [earliest(k) for k in range(0, len(book[19]), 2)]


def compare(row, rev, deep=None):
    _, words, raw = row
    marks, h = receiver(raw[1])
    forecast = {j: predict(h, j) for j in range(1, len(h)) if h[j]}
    # Now open the other books. Reconstruct every local mark independently.
    w = DECODE(words, rev)
    for u, v, seq in zip((19, 40), (8, 23), raw, strict=True):
        assert w[u][::2] == [v] * len(seq) and max(w[u][1::2]) <= 0
    arrivals = list(zip(branch(w, B["OTHER"]), branch(w, B["OUT"]), strict=True))
    first = list(map(min, arrivals))
    assert first == sorted(first)
    assert marks == [bisect_right(first, j) for j in range(len(h))]
    for j, d in forecast.items():
        paths = arrivals[marks[j] - 1]
        assert d == tuple(u for u, k in zip(BOTH, paths, strict=True) if k == j)
        if deep is not None and 12 <= j <= len(raw[1]) - 11:
            deep.append((h, j, d))
    return Counter(
        d for j, d in forecast.items() if 5 <= j <= len(raw[1]) - 7
    ), Counter(forecast.values())


def minimal(deep):
    # Every alignment containing the fresh receipt has the same test cases.
    def separates(offsets):
        mapping = {}
        for h, j, d in deep:
            key = tuple(h[j + k] for k in offsets)
            if mapping.setdefault(key, d) != d:
                return False
        return True

    assert len(deep) == 2736
    assert [i for i in range(12) if separates(range(-i, 12 - i))] == [4]
    assert not any(separates(range(-i, 11 - i)) for i in range(11))
    assert [
        i for i in range(-4, 8) if not separates([k for k in range(-4, 8) if i != k])
    ] == [-4, -2, 2, 4, 7]


def controls(rows, short, rev):
    _, a, m = rows[260]
    _, b, n = rows[520]
    # 40 alternates receipt and issue. Each signed entry has two hex digits.
    assert a[-1][: 4 * 162] == b[-1][: 4 * 162] and m[1][:162] == n[1][:162]
    assert m[1].index(276) == 158 and (m[1][162], n[1][162]) == (276, 279)

    def pair(words, i):
        w = DECODE(words, rev)
        return tuple(B["arrive"](w, B[path], i) for path in ("OTHER", "OUT"))

    assert pair(a, 155) == (160, 159) and pair(b, 155) == (159, 159)
    _, x, t = rows[None]
    _, y, s = short[5]
    assert (x[0], x[-1]) == (y[0], y[-1])
    assert list(map(len, t)) == list(map(len, s)) == [96, 216]
    assert t[1][:8] == s[1][:8] == m[1][:8] == [120] * 6 + [123] * 2
    assert t[1][8:14] == [123] * 5 + [126] and s[1][8] == 126
    assert pair(x, 2) == (7, 8) and pair(y, 2) == pair(a, 2) == (7, 7)
    assert predict(receiver(t[1])[1], 7) == BOTH


def check():
    # Full-turn menu. Rounding up the delivered count cannot exceed actual L.
    allocations = run_path(str(HERE / "grant_pair.py"))["allocations"]
    pure = []
    for g, (left, right) in allocations():
        assert (left + 3 * right) % 24 == 0 and left + right <= 624
        assert (left + right == 624) == (not any(g[:2]))
        if left + right == 624:
            pure.append(g[2])
    assert sorted(pure) == list(range(0, 1041, 26))
    read = P["C"]["READ"]
    old, short, extra, wide = (
        read(HERE / (name + ".json.gz"), digest)
        for name, digest in (
            ("crossed", P["C"]["DIGESTS"]["crossed"]),
            ("prefix_offsets", P["DIGEST"]),
            ("crossed_extra", P["C"]["DIGESTS"]["crossed_extra"]),
            ("wide", W["DIGEST"]),
        )
    )
    for rev, (key, start, original), (ks, lo, half), (tail, _), (kw, *blocks) in zip(
        (False, True), old, short, extra, wide, strict=True
    ):
        assert key == ks == kw == [rev, 0, 0, 0, 113, 118] and start == lo == [121, 122]
        deep = []
        rows = {}
        assert len(original[:-1]) == 1327
        for row in original[:-1]:
            g, _, raw = row
            assert sum(g) == 1040
            m = raw[1][-1] - 121
            r = len(raw[1])
            eligible = m + (-3 * r - m) % 24 + r == 624
            assert eligible == (not any(g[:2]))
            if eligible:
                rows[g[2]] = row
            if g == [0, 1040, 0, 0]:
                rows[None] = row
        assert set(rows) == set(range(0, 1041, 26)) | {None}
        totals = [compare(rows[y], rev, deep) for y in range(0, 1041, 26)]
        assert sum((p for p, q in totals), Counter()) == {
            BOTH: 2649,
            (38,): 243,
            (10,): 4,
        }
        assert sum((q for p, q in totals), Counter()) == {
            BOTH: 2793,
            (38,): 263,
            (10,): 4,
        }
        minimal(deep)
        assert [r[0] for r in half] == [[0, 0, y, 520 - y] for y in range(0, 521, 26)]
        assert sum((compare(row, rev)[0] for row in half), Counter()) == {
            BOTH: 623,
            (38,): 61,
            (10,): 2,
        }
        assert tail[1][0] == [0, 0, 848, 432] and compare(tail[1], rev)[0] == {
            BOTH: 107
        }
        controls(rows, half, rev)
        for y, (g, cut, *laps) in zip(WIDE, blocks, strict=True):
            assert g == [8, y, 23, 1040 - y] and cut == start and len(laps) == 104
            _, words, raw = rows[y]
            assert tuple(map(len, raw)) == W["FORECAST"][y]
            assert totals[y // 26][1] == WIDE[y]
            for posting, reports in laps:
                assert posting == words and CLIP(reports, cut) == CLIP(raw, start)
                cut = [i + len(s) for i, s in zip(cut, reports, strict=True)]
        print(
            "Reversed",
            rev,
            "3060 rises, 2896 full windows, 686 + 107 transfer windows, 520 repeats checked",
        )
    return True


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
