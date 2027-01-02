"""Retrospective endpoint timing tests on the eight crossed purchases."""

from collections import defaultdict
from fractions import Fraction
from graphlib import TopologicalSorter
from math import isqrt
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
P = run_path(str(HERE / "crossed.py"))
PAST = run_path(str(HERE / "two_returns.py"))["past"]
GRANTS = {
    (192, 192): [400, 400, 120, 120],
    (192, 264): [280, 280, 162, 318],
    (264, 192): [280, 280, 318, 162],
    (264, 264): [160, 160, 360, 360],
    (72, 240): [0, 0, 78, 442],
    (144, 480): [0, 0, 156, 884],
    (240, 72): [0, 0, 442, 78],
    (480, 144): [0, 0, 884, 156],
}


def select(rows, rev):
    marks, signed = {}, {}
    for grant, words, reports in rows:
        pair = tuple(map(len, reports))
        if pair not in GRANTS:
            continue
        assert pair not in marks and grant == GRANTS[pair]
        _, latest = PAST(words, rev)
        marks[pair] = []
        signed[pair] = []
        for u, raw, start in zip((19, 40), reports, (122, 121), strict=True):
            book = P["S"]["event"](words, u)
            signed[pair].append(book)
            f = [x - start for x in raw]
            marks[pair].append(f)
            assert len(book) == 2 * len(f)
            for i, j in enumerate(f, 1):
                assert book[2 * i - 2] == 3 and book[2 * i - 1] < 3
                counts = [i, max(0, j)]
                assert latest[u, 2 * i - 1] == (counts if u == 19 else counts[::-1])
    assert marks.keys() == GRANTS.keys()
    return marks, signed


def contrast(marks, signed):
    left, right = (144, 480), (480, 144)
    for k, n in enumerate((94, 93)):
        a, b = marks[left][k], marks[right][k]
        assert a[:n] == b[:n] and a[n] != b[n]
        assert signed[left][k][: 2 * n] == signed[right][k][: 2 * n]
    aa = [2, 10, 18, 28, 36, 46, 54, 64, 72, 82, 90]
    bb = [7, 15, 25, 33, 43, 51, 61, 69, 79, 87]
    for pair in (left, right):
        f, g = marks[pair]
        for i, j, k in zip(aa[:-1], bb, aa[1:], strict=True):
            assert g[j - 1] >= i and f[k - 1] >= j
    q = Fraction(left[1], left[0])
    inner = aa[6] - aa[4]
    ends = aa[1] - aa[0] + aa[-1] - aa[-2]
    assert (q - 1) * q**3 * inner / ends == Fraction(875, 9)
    assert (q - 1) * q**8 * (aa[1] - 1) / (aa[-1] - aa[-2]) > 40009


def chronology(marks):
    edges, sequences, last = defaultdict(list), {}, set()
    for pair, rows in marks.items():
        keys = [
            [(u, i, tuple(f[max(0, i - 3) : i - 1])) for i in range(1, len(f) + 1)]
            for u, f in enumerate(rows)
        ]
        sequences[pair] = keys
        for u, f in enumerate(rows):
            local, peer = keys[u], keys[1 - u]
            last.add(local[-1])
            for i, j in enumerate(f):
                preds = edges[local[i]]
                if i:
                    preds.append((local[i - 1], 1, 1))
                if j > 0:
                    preds.append((peer[j - 1], pair[u], pair[1 - u]))
    assert sum(map(sum, marks)) == 3696 and len(edges) == 2409
    assert len(last) == 16 and not any(
        x in last for e in edges.values() for x, _, _ in e
    )
    graph = {y: [x for x, _, _ in e] for y, e in edges.items()}
    order = list(TopologicalSorter(graph).static_order())
    rank = {}
    for y in order:
        rank[y] = 1 + max((rank[x] for x in graph[y]), default=0)
    assert max(rank.values()) == 486
    return sequences, edges, order


def dates(sequences, edges, order, varying):
    # Integer lower dates. Convert local units on every matched path.
    t = {}
    for y in order:
        t[y] = max(
            (
                1 + (isqrt(t[x] ** 2 * a // b) if varying else t[x])
                for x, a, b in edges[y]
            ),
            default=0,
        )
    # Only terminal dates can be irrational. Store and check squared dates.
    square = {x: v * v for x, v in t.items()}
    largest = 0
    for pair, keys in sequences.items():
        weights = pair if varying else (1, 1)
        scale = 1 + max(
            isqrt(square[s[-1]] // n) for s, n in zip(keys, weights, strict=True)
        )
        for s, n in zip(keys, weights, strict=True):
            assert t[s[0]] == 0
            square[s[-1]] = scale**2 * n
            for x, y in zip(s[:-1], s[1:], strict=True):
                assert square[y] >= (t[x] + 1) ** 2
                largest = max(largest, 1 + isqrt(square[y] - 1) - t[x])
    for y, preds in edges.items():
        for x, a, b in preds:
            assert square[x] * a < square[y] * b if varying else square[x] < square[y]
    return largest


def check():
    archive, extra = (
        P["READ"](HERE / (name + ".json.gz"), P["DIGESTS"][name])
        for name in ("crossed", "crossed_extra")
    )
    for rev, (key, start, main), (tail, _) in zip(
        (False, True), archive, extra, strict=True
    ):
        assert key == [rev, 0, 0, 0, 113, 118] and start == [121, 122]
        marks, signed = select(main + tail, rev)
        contrast(marks, signed)
        graph = chronology(marks)
        assert dates(*graph, False) == 16
        assert dates(*graph, True) == 739334
        print("Reversed", rev, "2409 keys, maximum gap ceilings 16 and 739334")
    return True


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
