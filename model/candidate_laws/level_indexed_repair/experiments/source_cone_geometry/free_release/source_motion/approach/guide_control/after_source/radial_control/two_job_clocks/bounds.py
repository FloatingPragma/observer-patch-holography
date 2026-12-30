"""Exact difference constraints for periodic marks with arbitrary station phases."""

from fractions import Fraction as F
from graphlib import TopologicalSorter


def constraints(books, epsilon):
    edges = {}
    for order, anchors in books:
        past = {}
        for event in TopologicalSorter(order).static_order():
            lower = {}
            for predecessor in order[event]:
                for site, value in past[predecessor].items():
                    lower[site] = max(lower.get(site, value + epsilon), value + epsilon)
            if event in anchors:
                here, date = anchors[event]
                for site, value in lower.items():
                    edge = (site, here)
                    edges[edge] = max(edges.get(edge, value - date), value - date)
                lower = {here: date}
            past[event] = lower
    return edges


def closure(edges):
    result = dict(edges)
    keys = set(x for edge in edges for x in edge)
    for k in keys:
        result[k, k] = max(result.get((k, k), 0), 0)
    for k in keys:
        for i in keys:
            if (i, k) not in result:
                continue
            for j in keys:
                if (k, j) in result:
                    via = result[i, k] + result[k, j]
                    result[i, j] = max(result.get((i, j), via), via)
    return result if all(result[k, k] == 0 for k in keys) else None


def replay(books, phases, epsilon):
    # Certificate on the full individual and matched-event partial order.
    for order, anchors in books:
        times = {}
        bottom = min(phases[a] + v for a, v in anchors.values()) - len(order)
        for node in TopologicalSorter(order).static_order():
            lower = max((times[p] + epsilon for p in order[node]), default=bottom)
            if node in anchors:
                home, date = anchors[node]
                times[node] = phases[home] + date
                assert times[node] >= lower
            else:
                times[node] = lower


def certify(books):
    weak = closure(constraints(books, 0))
    assert weak
    vac_p, occ_p = (False, "P"), (True, "P")
    occ_y, vac_o, occ_o = (True, "Y"), (False, "O"), (True, "O")
    # edges[a,b] is the propagated lower bound on date(b)-date(a).
    assert weak[occ_o, occ_y] >= -2
    assert weak[occ_o, vac_o] >= 0
    assert weak[vac_p, occ_p] >= -1
    assert 2 * 18 * (1 + 18) == 684 < F(687508, 1000)

    epsilon = F(1, 65536)
    merged = {}
    models = []

    def lower(edge, value):
        merged[edge] = max(merged.get(edge, value), value)

    for ratio in (1, 1024):
        # Use the SAME periodic phase of every physical motor and station in both
        # accounts. Only the hypothetical dates inside a tick may change.
        account = []
        for order, anchors in books:
            renamed = {
                event: ((ratio, *k) if isinstance(k, tuple) else k, date)
                for event, (k, date) in anchors.items()
            }
            account.append((order, renamed))
        for edge, value in constraints(account, epsilon).items():
            lower(edge, value)
        for occupied in (True, False):
            total = F(3, 4)
            outgoing = F(3, 8) / (1 if occupied else ratio)
            for start, duration in (("P", total), ("Y", outgoing)):
                a, b = (ratio, occupied, start), (ratio, occupied, "O")
                lower((a, b), duration)
                lower((b, a), -duration)
        models.append(account)
    paths = closure(merged)
    assert paths
    phases = {
        j: max(0, *(v for (_, k), v in paths.items() if k == j))
        for j in {k for _, k in paths}
    }
    assert all(phases[b] - phases[a] >= w for (a, b), w in merged.items())
    for account in models:
        replay(account, phases, epsilon)
    print(
        "Two-job clocks: outgoing vacant interval >= 1/18 period implies ratio <= 684;"
        " exact shared-phase replays admit ratios 1 and 1024 before that calibration."
    )
