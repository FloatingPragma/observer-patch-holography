"""Verify a common local suffix clock against every dependency and launch contrast."""

from collections import defaultdict, deque
from gzip import decompress
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
P = run_path(str(HERE / "prices.py"))
V = (3, 5, 7, 25, 27)


def panels():
    listener = P["L"]
    data = json.loads(decompress((HERE / "source.json.gz").read_bytes()))
    saved = json.loads(decompress((HERE / "listener.json.gz").read_bytes()))
    for kind, reverse in (
        ("collar", False),
        ("moved", False),
        ("collar", True),
        ("moved", True),
    ):
        for arm in (listener["S"]["A"], listener["S"]["B"]):
            words, _, _, _ = listener["decode"](data[arm], saved[arm], kind, reverse)
            yield words, data[arm]


def graph(books, sink):
    """All events, next entry and matched payment, with no scheduler dates."""
    prior = defaultdict(list)
    send = defaultdict(deque)
    for u, word in books.items():
        for i, (inc, v) in enumerate(word):
            prior[u, i] = [(u, i - 1)] if i else []
            if not inc and v != sink:
                send[u, v].append((u, i))
    for u, word in books.items():
        for i, (inc, v) in enumerate(word):
            if inc:
                prior[u, i].append(send[v, u].popleft())
    assert not any(send.values())
    return prior


def earlier(prior, u, v):
    stack = [v]
    visited = {v}
    while stack:
        for x in prior[stack.pop()]:
            if x == u:
                return True
            if x not in visited:
                stack.append(x)
                visited.add(x)
    return False


def extend(prior, dates, weak):
    """Insert every undated event strictly between its dated ancestors and successors."""
    unit = len(prior) + 1
    first = (min(dates.values()) - 1) * unit
    children = defaultdict(list)
    remaining = {}
    for v, before in prior.items():
        remaining[v] = len(before)
        for u in before:
            children[u].append(v)
    todo = deque(v for v, k in remaining.items() if not k)
    done = {}
    while todo:
        v = todo.popleft()
        t = max((done[u] for u in prior[v]), default=first)
        done[v] = unit * dates[v] if v in dates else t + int(not weak)
        assert done[v] >= t if weak else done[v] > t
        for u in children[v]:
            remaining[u] -= 1
            if not remaining[u]:
                todo.append(u)
    assert len(done) == len(prior)
    return len(done)


def labels(w, n, receipt):
    return {
        (v, i): (v, word[max(0, i + 1 - n) : i + 1])
        for v, word in w.items()
        if v in V
        for i, (inc, _) in enumerate(word)
        if not receipt or inc
    }


def compare(w, row, keys):
    for s in P["BASES"]:
        yield from P["intervals"](w, row, s, lambda u, i: keys.get((u, i)))


def accept(cases, graphs, n, receipt, proof, weak=False, reader=labels):
    costs, origins = proof
    by_trial = [reader(w, n, receipt) for w, _ in cases]
    keys = sorted(set().union(*(set(t.values()) for t in by_trial)))
    assert all(type(x) is int and x >= int(not weak) for x in costs)
    prices = dict(zip(keys, costs, strict=True))
    assert all(type(z) is int for z in origins)
    start = iter(origins)
    spans = {}
    matches = events = 0
    for ix, ((w, row), prior, t) in enumerate(
        zip(cases, graphs, by_trial, strict=True)
    ):
        dates = {}
        for v in V:
            current = next(start)
            for i in range(len(w[v])):
                if (v, i) in t:
                    current += prices[t[v, i]]
                    dates[v, i] = current
        events += extend(prior, dates, weak)
        if ix == 1:
            spans[1] = dates[27, 209] - dates[27, 207]
        if ix == 2:
            spans[2] = dates[27, 215] - dates[27, 211]
        for r in compare(w, row, t):
            assert sum(prices[k] * count for k, count in r.items()) == 0
            matches += 1
    assert next(start, None) is None and matches == 356
    print(
        "Admitted",
        n,
        "prices",
        len(keys),
        "range",
        min(costs),
        max(costs),
        "events",
        events,
        "comparisons",
        matches,
    )
    return spans[1], spans[2]


def check():
    cases = list(panels())
    graphs = [graph(w, row["sink"]) for w, row in cases]
    assert [len({w[u] for w, _ in cases}) for u in V] == [4, 4, 4, 4, 8]
    assert sum(map(len, graphs)) == 78080
    # B and moved A, ordinary priorities. Indices start at zero after the cut.
    for panel, u, i, credit in (
        (1, 27, 207, 205),
        (1, 27, 209, 206),
        (1, 5, 209, 253),
        (1, 5, 211, 254),
        (1, 5, 213, 255),
        (2, 5, 217, 258),
        (2, 5, 219, 259),
        (2, 27, 211, 207),
        (2, 27, 213, 208),
        (2, 27, 215, 209),
    ):
        w, row = cases[panel]
        assert w[u][i][0]
        assert row["start"][str(u)][0] + sum(inc for inc, _ in w[u][: i + 1]) == credit
    for panel, a, b in (
        (1, (27, 208), (5, 209)),
        (1, (5, 214), (27, 209)),
        (2, (5, 218), (27, 211)),
        (2, (27, 216), (5, 219)),
    ):
        assert earlier(graphs[panel], a, b)
    b, a = cases[1][0], cases[2][0]
    for v, i, j, k in ((5, 213, 219, 38), (27, 209, 215, 10)):
        assert b[v][i + 1 - k : i + 1] == a[v][j + 1 - k : j + 1]
        assert b[v][i - k] != a[v][j - k]
        assert not b[v][i - 1][0] and not a[v][j - 1][0]
    assert b[27][199] == (0, 12) and a[27][205] == (1, 44)
    proof = json.loads((HERE / "history.json").read_text())
    n, d = accept(cases, graphs, 11, True, proof["receipts"])
    a, b = accept(cases, graphs, 11, False, proof["signed"])
    assert a > b > 0
    near = accept(cases, graphs, 11, True, proof["equal"], True)
    far = accept(cases, graphs, 11, True, proof["increase"], True)
    assert (n, d) == (344, 16) and near == (1, 1) and far == (1, 0)
    print("Two intervals at 27", n, d, "weak directions", near, far)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
