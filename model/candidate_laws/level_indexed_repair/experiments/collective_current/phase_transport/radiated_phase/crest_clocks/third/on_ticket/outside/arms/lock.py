"""What two ordinary clocks can compare without dating a single payment."""

from collections import defaultdict, deque
from fractions import Fraction
from hashlib import sha256
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
PANEL = run_path(str(HERE.parents[6] / "flight_clocks/contact_clocks/panels.py"))
CHART = run_path(str(HERE / "robust.py"))
# First end, second end, common relay, two pilots and guaranteed comparisons.
PLAN = (
    (0, 12, 3, 11, 23, 6),
    (0, 4, 7, 17, 45, 4),
    (0, 4, 7, 65, 67, 5),
    (0, 10, 3, 7, 25, 149),
    (0, 10, 3, 7, 25, 485),
)


def guarantee(chart, core, stock, limit):
    """Lower bound by whole groups of three issues. Omitted neighbours pay zero."""
    import numpy as np

    index = {v: i for i, v in enumerate(chart)}
    for v, row in chart.items():
        local = [w for w in row if w in chart]
        assert len(row) == 3 and len(local) == len(set(local))
        assert all(w % 2 != v % 2 and v in chart[w] for w in local)
    missing = len(chart)
    sides = [np.array([index[v] for v in chart if v % 2 == lane]) for lane in (0, 1)]
    graph = np.array([[index.get(w, missing) for w in row] for row in chart.values()])
    routes = [graph[ix] for ix in sides]
    test = [index[h] for h in core]
    issued = np.zeros(missing + 1, dtype=np.int64)
    for n in range(1, limit + 1):
        for destinations, sources in zip(sides, routes):
            received = issued[sources] // 3
            available = stock - 1 + received[:, 0] + received[:, 1] + received[:, 2]
            issued[destinations] = np.minimum(issued[destinations] + 3, available)
        if min(issued[test]) < 3 * n:
            return n - 1
    return limit


def chain(books, x, y, relay, px, py):
    """For each x tick count the y ticks already needed via y -> relay -> x."""
    def preceding(site, incoming, outgoing, upstream=None):
        answer = [0]
        seen = 0
        for sent, v in PANEL["events"](site):
            if not sent and v == incoming:
                seen += 1
            if sent and v == outgoing:
                answer.append(seen if upstream is None else upstream[seen])
        if upstream is not None:
            assert seen == len(upstream) - 1
        return answer

    prior = preceding(books[y], py, relay)
    bound = preceding(books[relay], y, x, prior)
    ticks = [0]
    received = 0
    for sent, v in PANEL["events"](books[x]):
        if not sent and v == relay:
            received += 1
        if not sent and v == px:
            ticks.append(bound[received])
    assert received == len(bound) - 1
    return ticks


def receipt_indices(events, pilot):
    return (i for i, row in enumerate(events) if row == (False, pilot))


def predecessors(books, clocks, indices=receipt_indices):
    """Independent check with the local orders and all internal matched payments."""
    rows = {h: list(PANEL["events"](site)) for h, site in books.items()}
    incoming = defaultdict(int)
    edges = defaultdict(list)

    def edge(u, v):
        incoming[v] += 1
        edges[u].append(v)

    ticks = {}
    for h, events in rows.items():
        for i in range(1, len(events)):
            edge((h, i-1), (h, i))
        if h in clocks:
            ticks[h] = [(h, i) for i in indices(events, clocks[h])]
        for v in rows.keys() - {h}:
            issues = (i for i, row in enumerate(events) if row == (True, v))
            receipts = (j for j, row in enumerate(rows[v]) if row == (False, h))
            for i, j in zip(issues, receipts, strict=True):
                edge((h, i), (v, j))

    count = {node: i for dates in ticks.values() for i, node in enumerate(dates, 1)}
    todo = deque((h, 0) for h in rows if not incoming[h, 0])
    past = {node: dict.fromkeys(clocks, 0) for node in todo}
    done = 0
    while todo:
        node = todo.popleft()
        done += 1
        if node in count:
            past[node][node[0]] = count[node]
        for target in edges[node]:
            row = past.setdefault(target, dict.fromkeys(clocks, 0))
            for h in row:
                row[h] = max(row[h], past[node][h])
            incoming[target] -= 1
            if not incoming[target]:
                todo.append(target)
    assert done == sum(map(len, rows.values()))
    return {h: [0] + [past[node][v] for node in ticks[h]] for h in clocks for v in clocks if h != v}


def records():
    for path, digest in (
        ("pointer-books.json.gz", "932fcf8e66036494e3b31bdf118004469993d2afa7f30a316c76cb232af4be7a"),
        ("books.json.gz", "f0054e025b7200ba30fa2cd0b95c76ea3343fb00db4a8cda7171af29bc6b5fa0"),
    ):
        assert sha256((PANEL["HERE"] / path).read_bytes()).hexdigest() == digest
    return list(PANEL["archive"](True)) + list(PANEL["archive"]())[-2:]


def period(n, lag):
    """Open interval under the additional two constant-period hypotheses."""
    assert n > 2 * lag + 1
    low = Fraction(n - 1 - 2 * lag, n - 1)
    return low, 1 / low


def check():
    full, _ = CHART["load"]()
    for i, (sites, params) in enumerate(zip(records(), (*PLAN, PLAN[-1]), strict=True)):
        x, y, relay, p, q, n = params
        chart = {v: site["near"] for v, site in sites.items()}
        if i >= 3:
            assert all(full[v] == row for v, row in chart.items())
            chart = full
        assert guarantee(chart, params[:5], 4 if i < 4 else 6, n + 1) == n
        lag = 2 if i == 5 else 1
        for h, pilot in ((x, p), (y, q)):
            assert relay in chart[h] and pilot in chart[h] and h in chart[relay]
            order = sites[h]["priority"]
            assert (order.index(relay) < order.index(pilot)) == (lag == 1)
        books = {v: sites[v] for v in (x, y, relay)}
        dates = predecessors(books, {x: p, y: q})
        for u, v, a, b in ((x, y, p, q), (y, x, q, p)):
            bounds = chain(books, u, v, relay, a, b)
            assert bounds == dates[u]
            assert bounds[:n+1] == [max(0, j - lag) for j in range(n+1)]
        print(i, "guaranteed ticks", n, "maximum lead", lag, "conditional ratio", period(n, lag))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
