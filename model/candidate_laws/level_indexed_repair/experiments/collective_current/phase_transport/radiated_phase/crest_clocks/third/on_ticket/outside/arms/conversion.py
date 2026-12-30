"""An explicit clock assignment under one proposed inter-laboratory conversion."""

from collections import Counter, defaultdict
from fractions import Fraction as Q
import gzip
from itertools import groupby
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE / "flight.py"))
ORIGINAL = run_path(str(LAB["FIRST"] / "read.py"))
M = ORIGINAL["m"]
F, R, B = LAB["F"], LAB["R"], LAB["B"]
LOW, HIGH = Q(601876, 10**6), Q(6092, 10000)


def batches(panel):
    """Integer labels denote half a guide period. Read only the entries."""
    sent, received, order = {}, {}, []
    for u, (near, priority, word) in panel.items():
        g = -1
        counts = Counter()
        for incoming, block in groupby(word, key=lambda x: x >= 3):
            for j, t in enumerate(block):
                if incoming:
                    assert j < 3
                if g < 0 or (incoming and not j) or (not incoming and j and j % 3 == 0):
                    g += 1
                    if g:
                        order.append(((u, g-1), (u, g)))
                counts[t] += 1
                if incoming and priority[t-3] in panel:
                    received[priority[t-3], u, counts[t]] = (u, g), j
                elif not incoming and near[t] in panel:
                    sent[u, near[t], counts[t]] = (u, g), 3+j % 3
    assert sent.keys() == received.keys()
    return sent, received, order


def assign(sent, received, order):
    """Contract exact differences, then satisfy the remaining lower bounds."""
    graph = defaultdict(list)
    for k, (a, _) in sent.items():
        b, _ = received[k]
        graph[a].append((b, 1))
        graph[b].append((a, -1))
    root, phase = {}, {}
    for start in graph:
        if start in root:
            continue
        queue = [start]
        root[start], phase[start] = start, 0
        for a in queue:
            for b, step in graph[a]:
                if b not in root:
                    root[b], phase[b] = start, phase[a]+step
                    queue.append(b)
                assert phase[b] == phase[a]+step

    edges = {}
    for a, b in order:
        pair = root.get(a, a), root.get(b, b)
        need = phase.get(a, 0)+1-phase.get(b, 0)
        edges[pair] = max(edges.get(pair, need), need)
    origin = defaultdict(int)
    for _ in range(len(edges)+1):
        changed = False
        for (u, v), delta in edges.items():
            if origin[v] < origin[u]+delta:
                origin[v] = origin[u]+delta
                changed = True
        if not changed:
            break
    assert not changed

    def date(a):
        return origin[root.get(a, a)]+phase.get(a, 0)

    assert all(date(b) > date(a) for a, b in order)
    assert all(date(received[k][0])-date(a) == 1 for k, (a, _) in sent.items())
    return date


def opening(panel, prices):
    """The first two R releases enclose four ordinary priced transfers."""
    length = Q(0)
    for u, i, v, j in ((F, 4, R, 2), (R, 4, F, 5), (F, 6, B, 6), (B, 7, F, 7)):
        out, inc = panel[u][0].index(v), 3 + panel[v][1].index(u)
        a, b = panel[u][2][:i], panel[v][2][:j]
        assert a[-1] == out and b[-1] == inc and a.count(out) == b.count(inc)
        assert 288*prices[u, v] == (193 if R in (u, v) else 192)
        length += M["root"](prices[u, v])[0]
    word = panel[F][2]
    assert word[9] == panel[F][0].index(R) and word[:10].count(word[9]) == 2
    return length


def trains():
    dt, (_, longest) = M["anchors"]()
    old, full = (json.loads(gzip.decompress(path.read_bytes())) for path in
                 (HERE.parent / "books.json.gz", HERE / "flights.json.gz"))
    surveys = M["load"](HERE.parents[1] / "survey.json.gz")
    copies = M["load"](LAB["FIRST"].parent / "contacts.json.gz")
    assert len(copies) == 12
    total = 0
    for key, copy in copies.items():
        v, gap, arm, policy = key.split("/")
        assert policy == "period"
        base = old[f"52/{v}/{gap}/{arm}"]["books"]
        if gap == "2" and arm == "three":
            base = base | full[f"52/{v}"]["books"]
        panel = {int(u): (near, seq, bytes.fromhex(word)) for u, (near, seq, word) in base.items()}
        record = surveys[f"{v}/{gap}/{arm}/plain"]
        chart = {int(u): row for u, row in copy["chart"].items()}
        names = tuple(map(int, record["chart"]))
        assert len(names) == 17
        for u in names:
            assert list(panel[u][:2]) == chart[u] == record["chart"][str(u)]
            assert panel[u][2].hex() == record["cuts"]["zero"][str(u)]
        ds = ORIGINAL["far"]["WORK"]["table"](copy, names, chart, -1, 96)
        assert opening(panel, ds)*dt/longest > Q(200785, 100000)
        sent, received, order = batches(panel)
        date = assign(sent, received, order)
        marks = [date(sent[F, R, j][0]) for j in (1, 2, 8, 10)]
        assert marks[1]-marks[0] == 4 and marks[3]-marks[2] == 8
        assert sent[F, R, 1][1] == sent[F, R, 2][1]
        assert sent[F, R, 8][1] == sent[F, R, 10][1]
        sequence = [date(batch) for (a, b, j), (batch, _) in received.items()
                    if (a, b) == (F, R)]
        assert len({b-a for a, b in zip(sequence, sequence[1:])}) > 1
        used = Counter()
        for (a, b, j), (_, issue) in sent.items():
            if (a, b) in ds:
                used[a, b] += 1
                assert ds[a, b] > 0
                lag = Q(1, 2) + Q(received[a, b, j][1]-issue, 10**6)
                assert lag > 0 and lag**2 > HIGH**2 * ds[a, b]
        assert len(used) == 34 and max(ds[pair] for pair in used) == Q(194, 288)
        total += sum(used.values())
    assert total == 114396
    print(total, "ordered payments on 12 trains")


def totals():
    dt, lengths = M["anchors"]()
    table = {"optical": (dt, *lengths)}
    for q in M["local"]():
        a, b = M["root"](q)
        table[q] = 1, 2*a, 2*b
    data = M["load"](M["TRAIN"] / "echo/aperture/common.json.gz")
    local = M["LOCAL"]
    paths, times = local["clock_readings"](M["load"](local["HERE"] / "clocks.json.gz"))
    for name, path in paths.items():
        assert len(path)-1 == 2*times[name]
        table[name] = times[name], *M["path_bounds"](data[name], path)
    table.update(M["held"]())
    assert len(table) == 19
    for t, a, b in table.values():
        assert t-Q(1, 2) < LOW*a <= HIGH*b < t+Q(1, 2)
    gmin, gmax = dt/lengths[1], dt/lengths[0]
    assert HIGH**2 < Q(36, 97) < gmin**2
    # Increase the train dates alone by 0.8%. Even the strict-order
    # witness at HIGH then covers the exact optical price.
    assert gmax < Q(1008, 1000)*HIGH
    assert 4*M["root"](Q(193, 288))[0]*gmin > Q(201046, 100000)
    assert Q(201566, 100000) < 4*M["root"](Q(194, 288))[0]*gmin
    assert 4*M["root"](Q(194, 288))[1]*gmax < Q(201567, 100000)
    assert max(max(t-gmin*a, gmax*b-t) for t, a, b in table.values()) < Q(34, 1000)
    print("Half-period comparisons pass at T/G = 2 over", LOW, "to", HIGH)
    print("Exact optical price excludes 2 and admits 2.016 with the other totals rounded.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    totals()
    trains()
