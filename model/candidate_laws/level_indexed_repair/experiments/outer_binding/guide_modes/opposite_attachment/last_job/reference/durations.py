"""Exact elapsed-time freedom after identifying the entire common reference flight."""

from collections import defaultdict
from fractions import Fraction
from graphlib import TopologicalSorter
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent


def events(data, n):
    """Local order and paired issue/receipt supply all date inequalities."""
    sample = data["cases"][str(n)]["arms"]["ordinary"]
    chart = data["chart"]
    edges = []
    sent = defaultdict(list)
    received = defaultdict(list)
    for key, word in sample.items():
        u = int(key)
        for j, code in enumerate(bytes.fromhex(word)):
            ev = (n, u, j)
            if j:
                edges.append(((n, u, j - 1), ev))
            if code < 3:
                sent[u, chart[key][0][code]].append(ev)
            else:
                received[chart[key][1][code - 3], u].append(ev)
    assert sent.keys() == received.keys()
    for link in sent:
        edges.extend(zip(sent[link], received[link], strict=True))
    return edges, sent, received


def calibrated():
    d = json.loads((HERE / "common.json").read_text())
    path = d["path"]
    # Match the science start and first reply plus every issue and receipt of
    # the paid reference. Absolute dates on that path are otherwise free.
    links = [(195, 240), (240, 195), *zip(path, path[1:])]
    tables = {n: events(d, n) for n in (354, 355)}
    shared = {}
    for link in links:
        for col in (1, 2):
            (a,) = tables[354][col][link]
            (b,) = tables[355][col][link]
            shared[b] = a
    graph = TopologicalSorter()
    for edges, _, _ in tables.values():
        for a, b in edges:
            graph.add(shared.get(b, b), shared.get(a, a))
    order = list(graph.static_order())
    assert len(shared) == 2 * len(links) == 106
    assert len(order) == 314
    (f,) = tables[354][2][240, 195]
    (r,) = tables[354][2][152, 195]
    (early,) = tables[355][2][242, 195]
    (late,) = tables[354][2][242, 195]
    chain = [f, early, r, late]
    # The four dates are ordered by the two receiver words alone.
    for n, expected in ((355, [240, 242, 152]), (354, [240, 152, 242])):
        assert [
            d["chart"]["195"][1][v - 3]
            for v in bytes.fromhex(d["cases"][str(n)]["arms"]["ordinary"]["195"])
            if v >= 3
        ] == expected
    assert sorted(chain, key=order.index) == chain
    return order, chain


def place(order, anchors, times):
    """Interpolate a strict date on a finite linear extension, fixing the specified dates."""
    indices = [order.index(node) for node in anchors]
    assert all(a < b for a, b in zip(indices, indices[1:]))
    assert all(a < b for a, b in zip(times, times[1:]))
    ticks = [indices[0] - len(order) - 1, *indices, indices[-1] + len(order) + 1]
    values = [times[0] - 1, *times, times[-1] + 1]
    dates = {}
    for i, j, x, y in zip(ticks, ticks[1:], values, values[1:]):
        for k in range(max(i, 0), min(j, len(order) - 1) + 1):
            dates[order[k]] = x + (y - x) * Fraction(k - i, j - i)
    assert all(dates[a] < dates[b] for a, b in zip(order, order[1:]))
    assert [dates[node] for node in anchors] == list(times)
    return dates


def check():
    data = json.loads((HERE / "common.json").read_text())
    for n in (354, 355):
        edges, _, receipts = events(data, n)
        graph = TopologicalSorter()
        for a, b in edges:
            graph.add(b, a)
        order = list(graph.static_order())
        (start,) = receipts[240, 195]
        (end,) = receipts[242, 195]
        (ref,) = receipts[152, 195]
        if n == 354:
            place(order, [start, ref, end], (0, Fraction(1, 2), 1))
        else:
            place(order, [start, end, ref], (0, 1, 2))
    print(
        "Separate reference durations admit one common science interval on both trials."
    )
    order, anchors = calibrated()
    # Both copies use the same dates on all 106 matched events.
    for a, b in ((Fraction(999, 1000), Fraction(1001, 1000)), (Fraction(1, 10), 10)):
        place(order, anchors, (0, a, 1, b))
    print(len(order), "events after matching 106 events across the two runs.")
    print("For a transferable reference of one unit: any 0 < T355 < 1 < T354 fits.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
