"""Exact drift bounds using local intervals on repeated pairs of tickets."""

from collections import Counter, defaultdict
from fractions import Fraction
import gzip
from itertools import accumulate, combinations, groupby
import json
from pathlib import Path
from runpy import run_path


HERE = Path(__file__).resolve().parent
W = run_path(str(HERE / "repeated_words.py"))
R = W["reader"]
EXTRA = {123586, 123596, 123609, 129317, 129323,
         129338, 129340, 129343, 129388, 129406}


def cases():
    """Keep the original three targets, including the ambiguous one."""
    sample = R["sample"]
    for path in (sample["FILE"], sample["EXTRA"]):
        for seed, _, pages in json.loads(gzip.decompress(path.read_bytes())):
            for books, u, i, paths in W["matches"](pages):
                assert [len(p) for p in paths] == [3, 5]
                panel = R["region"](u, 3)
                yield str(seed), pages, books, u, i, panel
                if seed == 86067:
                    yield "86067+", pages, books, u, i, panel | EXTRA


def tickets(pages, books, panel):
    """Match immediate payments, with a separate variable for each intake."""
    words = {}
    credits = {}
    for u in sorted(panel):
        seq = W["words"](pages[str(u)])
        # There is no deferred issue to place in these particular windows.
        for paying, block in groupby(bytes.fromhex(pages[str(u)]), lambda b: b % 8 < 3):
            assert 1 <= len(list(block)) <= 3
        assert len(seq) == len(books[u].blocks)
        credits[u] = list(accumulate(map(len, books[u].blocks)))
        for j, (incoming, outgoing) in enumerate(seq):
            assert outgoing or j == len(seq) - 1
            words[u, j] = (u, incoming, outgoing)

    edges = {}
    for (u, j), (_, _, outgoing) in words.items():
        sides = R["neighbours"](u)
        paid = [b for b in outgoing if sides[b % 8] >= 0]
        for byte, (v, n) in zip(paid, books[u].after[j], strict=True):
            assert sides[byte % 8] == v
            if v in panel:
                k = books[v].arrivals[u, n]
                slot = books[v].blocks[k].index((u, n))
                assert words[v, k][1][slot] >> 3 == byte >> 3
                key = (u, j, v)
                assert key not in edges
                edges[key] = (u, j), (v, k)
    return words, edges, credits


def combination(terms, edges, words):
    """Cancel every repeated transfer type. Charge one diameter per positive unit."""
    endpoints = Counter()
    types = Counter()
    budget = 0
    for v, j, w, coeff in terms:
        assert type(coeff) is int and coeff
        a, b = edges[v, j, w]
        endpoints[b] += coeff
        endpoints[a] -= coeff
        types[words[a], words[b]] += coeff
        budget += max(0, coeff)
    assert not any(types.values())
    return endpoints, budget


def certificate(terms, edges, words, u, i):
    """Prove m (2X - Y) by cancellation."""
    endpoints, budget = combination(terms, edges, words)
    m = -endpoints[u, i + 2]
    assert m > 0
    assert endpoints == Counter({(u, i): -2*m, (u, i+1): 3*m, (u, i+2): -m})
    return Fraction(m, budget)


def spread(dates, words, edges):
    """An integer witness must respect every local order and directed match."""
    assert dates.keys() == words.keys()
    groups = defaultdict(list)
    for (v, j), t in dates.items():
        assert type(t) is int
        if j:
            assert t > dates[v, j - 1]
    for a, b in edges.values():
        lag = dates[b] - dates[a]
        assert lag > 0
        groups[words[a], words[b]].append(lag)
    return max(max(group) - min(group) for group in groups.values())


def uniform(words, edges):
    """Construct an alternative assignment with one unit per transfer."""
    constraints = defaultdict(list)
    for a, b in edges.values():
        constraints[a].append((b, 1))
        constraints[b].append((a, -1))
    for v, j in words:
        if j:
            constraints[v, j - 1].append(((v, j), 1))
    constraints[None] = [(a, 0) for a in words]
    dates = R["longest"](constraints, None, len(words) + 1)
    del dates[None]
    assert all(dates[b] - dates[a] == 1 for a, b in edges.values())
    assert spread(dates, words, edges) == 0
    return dates


def rate_error(u, words, edges, credits):
    """Smallest worst disagreement on incident contacts for per-home affine credits."""
    repeats = defaultdict(list)
    for a, b in edges.values():
        if u in (a[0], b[0]):
            repeats[words[a], words[b]].append((a, b))
    spans = defaultdict(set)
    for rows in repeats.values():
        for (a, b), (c, d) in combinations(rows, 2):
            if b[0] == u:
                a, b, c, d = b, a, d, c
            v = b[0]
            m = credits[u][c[1]] - credits[u][a[1]]
            n = credits[v][d[1]] - credits[v][b[1]]
            assert m > 0 and n > 0
            spans[v].add((m, n))
    for v, pairs in sorted(spans.items()):
        error, rate, one, two = max(
            (Fraction(m*q - p*n, n + q), Fraction(m + p, n + q), (m, n), (p, q))
            for m, n in pairs for p, q in pairs
        )
        assert max(abs(m - rate*n) for m, n in pairs) == error
        yield error, v, rate, one, two


def report():
    saved = json.loads((HERE / "drift.json").read_text(encoding="utf-8"))
    for name, pages, books, u, i, panel in cases():
        words, edges, credits = tickets(pages, books, panel)
        marks = [(u, j) for j in range(i, i + 3)]
        assert len({words[a] for a in marks}) == 1
        a, b, c = marks
        first, mid, last = credits[u][i:i + 3]
        assert last - mid == mid - first == 3
        ordinary = uniform(words, edges)
        assert ordinary[b] - ordinary[a] == 2 and ordinary[c] - ordinary[b] == 4

        item = saved.pop(name)
        dates = {(v, j): t for v, row in item["dates"] for j, t in enumerate(row)}
        diameter = spread(dates, words, edges)
        x = dates[b] - dates[a]
        assert dates[c] - dates[b] == x
        threshold = Fraction(diameter, x)
        if name == "86067":
            assert not threshold and not item["terms"]
        else:
            assert certificate(item["terms"], edges, words, u, i) == threshold
        error, v, rate, one, two = max(rate_error(u, words, edges, credits))
        yield name, u, first, len(panel), threshold, error / 3, v, rate, one, two
    assert not saved


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    for row in report():
        print(*row)
