"""Certify local return probabilities with complex balls on a registered tree."""

import json
from collections import deque
from functools import lru_cache
from itertools import combinations, pairwise
from pathlib import Path

import networkx as nx
from flint import acb, arb, ctx

from ..boundary.source import register
from ..echo.solve import calendar

HERE = Path(__file__).resolve().parent
PREC = 192
OMIT = (0, 6)
J = 4


def load():
    reg, seen = register()
    data = json.loads((HERE.parent / "stationarity" / "ceiling.json").read_text())
    assert reg["sha256"] == data["manifest"] and reg["records"] == data["catalogue"]
    assert (
        data["order"] == [list(t) for t in reg["order"]]
        and data["sites"] == reg["sites"]
    )
    fields = [tuple(row) for row, _ in data["words"]]
    assert len(fields) == 432 and sum(n for _, n in data["words"]) == 8192
    return reg, fields, fields.index(tuple(seen["matched"]))


def tree(reg, missing=OMIT):
    return reg | {"trees": [[i for i in range(16) if i not in missing]]}


def topology(reg, sender):
    """Orient at the actual sender, keeping link levels in lower-to-upper order."""
    slots, period = calendar(reg, 0)
    sites = reg["sites"]
    n = len(sites)
    root = sites.index(sender)
    grid = [[] for _ in sites]
    for k in slots:
        u, v = map(sites.index, reg["order"][k][1:])
        grid[u].append((v, k, 1))
        grid[v].append((u, k, -1))
    seen = {root}
    queue = deque([root])
    route = []
    steps = [[] for _ in range(period)]
    while queue:
        x = queue.popleft()
        for y, k, sign in grid[x]:
            if y in seen:
                continue
            seen.add(y)
            queue.append(y)
            route.append((x, y, k, sign))
            steps[slots[k] - 1].append((x, y))
    assert len(route) == len(slots) == n - 1
    idle = [
        sorted(set(range(n)).difference(i for pair in layer for i in pair))
        for layer in steps
    ]
    return root, route, steps, idle


@lru_cache
def phase(n):
    assert ctx.prec == PREC
    return acb(0, -arb(n) / 108).exp()


@lru_cache
def gate(low, high):
    assert ctx.prec == PREC
    g = arb.pi() / 4
    d = arb(high - low) / 216
    w = (g * g + d * d).sqrt()
    f = acb(0, -arb(low + high) / 216 - g).exp()
    b = acb(0, w.sin() / w)
    return f * (w.cos() + b * d), f * (w.cos() - b * d), f * b * g


def one(plan, word, stop, j=J):
    root, route, steps, idle = plan
    levels = [0] * (1 + len(route))
    for x, y, k, sign in route:
        levels[y] = levels[x] + j * (j + 2 * sign * word[k])
    steps = [[(x, y, *gate(levels[x], levels[y])) for x, y in pairs] for pairs in steps]
    idle = [[(i, phase(levels[i])) for i in indices] for indices in idle]
    v = [acb(0) for _ in levels]
    v[root] = acb(1)
    out = []
    for _ in range(stop):
        for pairs, waiting in zip(steps, idle, strict=True):
            for i, factor in waiting:
                v[i] = v[i] * factor
            for x, y, a, d, b in pairs:
                v[x], v[y] = a * v[x] + b * v[y], b * v[x] + d * v[y]
        out.append(abs(v[root]) ** 2)
    return out


def gaps(probabilities):
    """Certify that the ranking by midpoint is strict. Compare all adjacent intervals."""
    order = sorted(range(len(probabilities)), key=lambda i: float(probabilities[i]))
    pairs = [(probabilities[b] - probabilities[a], a, b) for a, b in pairwise(order)]
    gap, x, y = min(pairs, key=lambda item: float(item[0]))
    if not all(d > 0 for d, _, _ in pairs):
        return {"unresolved": [x, y], "value": str(gap)}
    lower = int(float(gap) * 10**15) - 1
    assert lower > 0 and all(d * 10**15 > lower for d, _, _ in pairs)
    return {"lower_e15": lower, "pair": [x, y]}


def cover(reg, fields):
    """Check every tree. Equal inputs on it are indistinguishable in any such release."""
    options = []
    histogram = {}
    for omitted in combinations(range(16), 2):
        t = tree(reg, omitted)
        edges = t["trees"][0]
        graph = nx.Graph([reg["order"][k][1:] for k in edges])
        graph.add_nodes_from(reg["sites"])
        if not nx.is_tree(graph):
            continue
        visible = len({tuple(f[k] for k in edges) for f in fields})
        histogram[str(visible)] = histogram.get(str(visible), 0) + 1
        if visible < len(fields):
            continue
        dist = nx.single_source_shortest_path_length(graph, 1104)
        row = []
        for visit in range(1, 9):
            ks = [k for k in edges if min(dist[a] for a in reg["order"][k][1:]) < visit]
            row.append(len({tuple(f[k] for k in ks) for f in fields}))
        options.append({"omitted": list(omitted), "upper_bounds": row})
    assert len(options) == 2 and all(k["upper_bounds"][5] < 432 for k in options)
    return {"counts_by_visible": histogram, "eligible": options}


def certify():
    reg, fields, matched = load()
    design = tree(reg)
    assert all(f[i] == 0 for f in fields for i in OMIT)
    result = {
        "manifest": reg["sha256"],
        "omitted": list(OMIT),
        "contrast": J,
        "matched": matched,
        "trees": cover(reg, fields),
        "senders": {},
    }
    rates = {}
    with ctx.workprec(PREC):
        for s in reg["sites"]:
            plan = topology(design, s)
            records = [one(plan, f, 13) for f in fields]
            last = [x[-1] for x in records]
            grid = [round(float(x) * 10**15) for x in last]
            assert all(abs(x * 10**15 - v) < 1 for v, x in zip(grid, last, strict=True))
            rates[str(s)] = grid
            result["senders"][str(s)] = {
                "local_visits": 13
                * sum(s in design["order"][k][1:] for k in design["trees"][0]),
                "thirteen": gaps(last),
            }
            if s == 1104:
                result["seven"] = gaps([v[6] for v in records])
    return result, rates


if __name__ == "__main__":
    result, rates = certify()
    print(json.dumps(result, indent=2))
    (HERE / "certificate.json").write_text(json.dumps(result, indent=2) + "\n")
    (HERE / "rates.json").write_text(json.dumps(rates, separators=(",", ":")) + "\n")
