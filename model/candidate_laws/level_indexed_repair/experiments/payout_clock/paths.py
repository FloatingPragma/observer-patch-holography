"""Four paths test one affine conversion across five consecutive purchases."""
from graphlib import TopologicalSorter
from gzip import decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
RATES = run_path(str(HERE / "rates.py"))
SOURCE = RATES["SOURCE"]
A = SOURCE["A"]
DIGEST = "d3c35f80f8013376a4f4a38ada4fc356f36f0ce5637e9e55a2ef74a18e24001d"
TOTALS = [(23, 18), (41, 26), (52, 39), (60, 56), (77, 65)]


def replay(key, opening, cases, batches=None, totals=TOTALS):
    plan = run_path(str(HERE / "acquire.py"))
    if batches is None:
        batches = plan["PATHS"]
    assert [tuple(g) for g, _, _ in cases] == batches
    r = A["W"]["Replay"](opening, key[0], 21, 0, 38, 0)
    for (grants, words, marks), counts in zip(cases, totals, strict=True):
        before = [len(w) for w in r.words.values()]
        lo = list(map(len, r.raw))
        for peer, amount in zip(plan["WORKERS"][:len(grants)], grants, strict=True):
            r.stock[peer] += amount
        r.finish()
        assert tuple(map(len, r.raw)) == counts
        assert [w[k:].hex() for w, k in zip(r.words.values(), before, strict=True)] == words
        assert [w[k:] for w, k in zip(r.raw, lo, strict=True)] == marks
    return r.report()


def ancestors(graph, order, *chains):
    """Last strictly earlier event on each chain, via signed postings alone."""
    labels = [{e: i for i, e in enumerate(chain, 1)} for chain in chains]
    known, prior = {}, {}
    for e in order:
        prior[e] = [max((known[p][k] for p in graph[e]), default=0) for k in range(len(chains))]
        known[e] = [table.get(e, last) for table, last in zip(labels, prior[e], strict=True)]
    return prior


def paths(words, raw, rev):
    book = A["P"]["decode"](words, rev)
    graph = A["T"]["predecessors"](book)
    order = tuple(TopologicalSorter(graph).static_order())
    X, Y = ([(u, i) for i, v in enumerate(book[u], 1) if v > 0] for u in (19, 40))
    V, index = [], 0
    for step in SOURCE["launches"](book[23]).steps:
        index += len(step)
        V.append((23, index))
    assert len(X) == 77 and len(Y) == len(V) == 65
    x, y = RATES["links"](words, rev, raw)
    prior = ancestors(graph, order, X, Y, V)
    lower, upper = [], []
    dates = {}
    for i, e in enumerate(X, 1):
        dates[e] = 4 * (i + x[i])
        j = prior[e][2]
        if j:
            assert i > y[j]
            if i + x[i] < j + y[j]:
                lower.append((i, x[i], j, y[j]))
    for j, (e, f) in enumerate(zip(Y, V, strict=True), 1):
        dates[e] = 4 * (j + y[j])
        i, last, _ = prior[f]
        assert y[j] == (i if i else -1)
        assert prior[e][2] <= j
        assert prior[e][0] == i
        if i:
            assert x[i] < j
        if i and j - x[i] == 1:
            upper.append((i, x[i], j, y[j]))
        k = 1 + 3 * ((j - 2) // 3) if j > 1 else -1
        assert last == max(0, k)
        assert 1 <= j - k <= 3
        dates[f] = 4 * (k + y[j]) + (j - k)
    assert lower == [(22, 13, 16, 20), (52, 34, 37, 50)]
    assert upper == [(41, 25, 26, 41), (77, 64, 65, 77)]
    assert RATES["possible"](graph, order, dates)
    # Check a member of the reciprocal family separately at b = 2,
    # delta = 1/2. Dates are in halves.
    unequal = {e: 2 * (2 * i + x[i]) for i, e in enumerate(X, 1)}
    for j, (e, f) in enumerate(zip(Y, V, strict=True), 1):
        unequal[e] = 2 * (j + 2 * y[j])
        unequal[f] = unequal[e] - 1
    assert RATES["possible"](graph, order, unequal)
    # A reset of just one relative origin changes the conclusion.
    # Work in halves, with a two-unit gap after each grant.
    reset = {}
    left = right = 0
    for g, ((i, j), offset) in enumerate(zip(TOTALS, (3, 1, 3, 1, 1), strict=True)):
        for k in range(left + 1, i + 1):
            reset[X[k - 1]] = 2 * (k + x[k]) + offset + 4 * g
        for k in range(right + 1, j + 1):
            reset[V[k - 1]] = 2 * (k + y[k]) + 4 * g
            reset[Y[k - 1]] = reset[V[k - 1]] + 1
        segment = [reset[e] for e in X[left:i] + Y[right:j] + V[right:j]]
        if g:
            assert min(segment) - previous >= 2
        previous = max(segment)
        left, right = i, j
    assert RATES["possible"](graph, order, reset)
    # With a reported barrier after each purchase, every earlier dated
    # posting also has to precede every later one. Work in quarter units.
    delays = []
    left = right = 0
    for i, j in TOTALS:
        segment = [dates[e] for e in X[left:i] + Y[right:j] + V[right:j]]
        if left:
            delays.append(previous - min(segment))
        previous = max(segment)
        left, right = i, j
    assert max(delays) == 5
    return delays


def check():
    data = decompress((HERE / "paths.json.gz").read_bytes())
    assert sha256(data).hexdigest() == DIGEST
    results = []
    for row, base in zip(json.loads(data), SOURCE["read"](), strict=True):
        assert row[:2] == base[:2]
        key, opening, *cases = row
        assert key == [bool(results), 0, 0, 1, 113, 118]
        assert opening[0] == [121, 122] and opening[1][list(A["D"]).index(23)] == [120, 121]
        words, raw = replay(key, opening, cases)
        results.append(paths(words, raw, key[0]))
    assert len(results) == 2 and results[0] == results[1]
    return results[0]


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print("Gaps needed between purchases, strict lower bounds in quarters", check())
