"""First deliveries on two late chains. Use only the tagged books and prior purchases."""

from fractions import Fraction as Q
from hashlib import sha256
from itertools import combinations
import json
import lzma
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
FIRST = run_path(str(HERE / "flight.py"))["FIRST"]
OLD = run_path(str(FIRST / "read.py"))
ORDER = run_path(str(FIRST.parent / "causal.py"))
MODEL = OLD["m"]
FAR = OLD["far"]
F, P = FAR["F"], FAR["P"]
# Positions in the selected path. Charge neither of the final pilot contacts.
SWITCH = (
    (1, 1, 1, 1, 1, 2, 2, 4, 4, 4, 4, 4, 0, 8, 8, 16, 16, 16),
    (1, 1, 1, 1, 1, 2, 2, 2, 2, 4, 4, 4, 4, 8),
)


def load():
    raw = lzma.decompress((HERE / "late.json.xz").read_bytes())
    assert sha256(raw).hexdigest() == "8247cfb2497dd8d3a15a70f659333da38b214a79a2d9a41e6e386b190a84bc82"
    return json.loads(raw)


def route(win, chart, bare):
    key = f"{win}/2/three/"
    row = OLD["load"](MODEL["TRAIN"] / "on_ticket/survey.json.gz")[key + "plain"]
    bids = OLD["load"](FIRST.parent / "contacts.json.gz")[key + "period"]
    assert row["chart"] == chart and bare == row["cuts"]["zero"]
    assert all(FAR["strip"](bids["books"]["zero"])[h] == word for h, word in bare.items())
    near = {int(h): row for h, row in bids["chart"].items()}
    assert all(near[int(h)] == r for h, r in chart.items())
    costs = FAR["WORK"]["table"](bids, tuple(map(int, chart)), near, -1, 96)
    events = FAR["decode"](row, bare)
    words = FAR["directions"](events)
    graph = ORDER["ordered"](words, costs)
    _, (start, stop, walk) = ORDER["limit"](ORDER["panel"](words, graph, "all", False, (F, P)))
    path = [(graph[0][i], graph[0][j]) for i, j, w in walk if w]
    assert (start, stop, len(path)) == ((269, 270, 20), (236, 237, 16))[win]
    assert path[-2][0][0] == F and path[-2][1][0] == P and path[-1][1][0] == F
    return row, words, costs, path, start


def ceiling(stations, bits):
    """Ignore other routes. A constant payload can be new only on first visits."""
    legs = len(stations) - 1
    best = 0
    for cuts in combinations(range(1, legs), bits - 1):
        fresh = sum(len(set(stations[a:b+1])) - 1
                    for a, b in zip((0, *cuts), (*cuts, legs)))
        best = max(best, fresh)
    return best


def witness(win, writers, chart, shots):
    assert len(shots) == 32 and len(writers) == 5
    row, words, prices, path, start = route(win, chart, shots[0])
    logs = [FAR["decode"](row, shot) for shot in shots]
    for book, log in zip(shots, logs, strict=True):
        assert FAR["strip"](book) == shots[0]
        for u, entries in log.items():
            for v in set(words[u]) & log.keys():
                assert [z for peer, z in entries if peer == v] == [
                    z for peer, z in log[v] if peer == -u]
    for setting, log in enumerate(logs):
        author = {(h, n): 1 << k for k, (h, n) in enumerate(writers) if setting & (1 << k)}
        for u, entries in log.items():
            known = 0
            for i, (peer, mark) in enumerate(entries):
                known |= author.get((u, i), 0)
                if peer < 0:
                    known |= mark
                else:
                    assert mark == known
    for h, n in writers:
        assert words[h][n-1] < 0 < words[h][n]
    stations = [F] + [v for _, (v, _) in path[:-2]]
    cap = [ceiling(stations, k) for k in range(1, 7)]
    assert cap == ([8, 13, 15, 16, 17, 18], [9, 12, 13, 14, 14, 14])[win]
    costs = []
    marks = [i for i, v in enumerate(words[F]) if v == -P]
    previous = F, marks[start-1]
    for k, ((u, n), (v, j)) in enumerate(path):
        assert previous[0] == u and previous[1] < n
        previous = v, j
        assert words[u][n] == v and words[v][j] == -u
        assert words[u][:n+1].count(v) == words[v][:j+1].count(-u)
        if k >= len(path) - 2:
            continue
        bit = SWITCH[win][k]
        known = 0
        for pos, (writer, t) in enumerate(writers):
            if writer == v and t <= j:
                known |= 1 << pos
        for _, tag in logs[31][v][:j]:
            known |= tag
        learned = logs[31][v][j][1] & ~known
        if not bit:
            assert not learned
            continue
        assert learned & bit
        for active in range(32):
            if active & bit:
                on, off = logs[active][v], logs[active ^ bit][v]
                assert on[:j] == off[:j] and on[j][1] & bit
                assert on[j][1] ^ off[j][1] == bit
        first = next(t for t in range(j+1, len(words[v])) if words[v][t] > 0)
        assert logs[31][v][first][1] & bit
        assert path[k+1][0][0] == v and first <= path[k+1][0][1]
        costs.append(prices[u, v])
    assert previous == (F, marks[start])
    assert len(costs) == cap[4]
    lo, hi = OLD["length_bounds"](costs)
    print(win, "budgeted legs", len(costs), "length", float(lo), "through", float(hi))
    return len(costs), lo, hi


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    for window, data in enumerate(load()):
        witness(window, *data)
