"""Recover signed displacements from prompt field polarities and local cyclic order."""

from collections import Counter, defaultdict, deque
from itertools import combinations
import json
from pathlib import Path

from . import mark_fields as field
from .turned_clock import PANELS
from ..row_26 import screen_inputs, screen_patch

OUT = Path(__file__).with_suffix(".json")
BLIND = (1597149480, 1597149688, 1597149690)


def groups(data, names, ports, areas, parity):
    pairs = dict(zip(data["ids"], data["pairs"], strict=True))
    original = sorted({n for group in PANELS for i in group for n in pairs[i]})
    old = {n for pair in data["pairs"] for n in pair}
    fresh = [
        int(n)
        for n, p in zip(names, parity, strict=True)
        if not p
        and n not in old
        and n in ports
        and len(field.known(ports[n], areas)) == 3
    ][:16]
    return original, list(BLIND), fresh


def signs(senders, ears, ports, areas, rotation):
    # Sparse first write. Ears off the excited faces give exact zeros.
    hearing = defaultdict(set)
    for o in ears:
        for i, row in enumerate(ports[o]):
            for f in row or ():
                hearing[f].add((o, i))
    panel = {}
    for x in senders:
        support = field.known(ports[x], areas)
        assert len(support) == 3
        for o, i in set.union(*(hearing[f] for f in support)):
            row = ports[o][i]
            bits = [0] * 3
            for j, u in enumerate(ports[x]):
                # One shared face contributes one product. For two shared
                # faces both products have the same sign, whatever the areas.
                a = sum(row.get(f, 0) * s for f, s in u.items())
                bits[(j + rotation(x)) % 3] = (a > 0) - (a < 0)
            panel[x, o, (i + rotation(o)) % 3] = tuple(bits)
    return panel


def match(panel):
    candidates = defaultdict(set)
    for (x, o, i), bits in panel.items():
        if sorted(bits) == [-1, 1, 1]:
            candidates[x, bits.index(-1)].add((o, i))
    graph = defaultdict(dict)
    for (x, j), opts in candidates.items():
        if len(opts) == 1:
            ((o, i),) = opts
            graph[x][o] = j
            graph[o][x] = i
    return graph, candidates


def squared(senders, graph):
    # A new frame on every component. Only measured peer slots are transported.
    labels = {}
    for x in senders:
        if x in labels:
            continue
        labels[x] = x, 0, 1, (0, 0, 0)
        queue = deque([x])
        while queue:
            m = queue.popleft()
            root, offset, sign, counts = labels[m]
            for n, k in graph[m].items():
                axis = (k + offset) % 3
                target = list(counts)
                target[axis] += sign
                new = root, (axis - graph[n][m]) % 3, -sign, tuple(target)
                if n in labels:
                    if labels[n] != new:
                        raise ValueError("Inconsistent turn or count around circuit")
                else:
                    labels[n] = new
                    queue.append(n)
    norms = {}
    for a, b in combinations(senders, 2):
        if labels[a][0] == labels[b][0]:
            delta = [u - v for u, v in zip(labels[a][3], labels[b][3], strict=True)]
            assert sum(delta) == 0
            norms[a, b] = sum(x * x for x in delta) // 2
    return norms, sorted(Counter(labels[i][0] for i in senders).values())


def report():
    data = screen_inputs.read()
    names, links, parity = screen_patch.read()
    ports, areas = field.chart()
    ears = [int(n) for n, p in zip(names, parity, strict=True) if p and n in ports]
    panels = groups(data, names, ports, areas, parity)
    records = []
    for senders in panels:
        raw = signs(senders, ears, ports, areas, lambda n: (n // 7 + n) % 3)
        g, opts = match(raw)
        assert len(opts) == 3 * len(senders)
        norm, sizes = squared(senders, g)
        unit = [
            pair
            for pair in combinations(senders, 2)
            if g[pair[0]].keys() & g[pair[1]].keys()
        ]
        assert unit == [pair for pair, d in norm.items() if d == 1]
        records.append(
            dict(
                names=senders,
                components=sizes,
                nonzero_rows=len(raw),
                slot_options=sorted(Counter(map(len, opts.values())).items()),
                links=len(unit),
                compared=len(norm),
                squares=[norm.get(pair) for pair in combinations(senders, 2)],
            )
        )
    # Scoring only. Held contacts and matched slot labels are unavailable above.
    adjacency = {
        int(n): {int(names[k]) for k in row if k >= 0}
        for n, row in zip(names, links, strict=True)
    }
    for rec in records:
        for (a, b), d in zip(
            combinations(rec["names"], 2), rec["squares"], strict=True
        ):
            assert bool(adjacency[a] & adjacency[b]) == (d == 1)
    return dict(
        manifest=data["manifest_sha256"],
        patch=screen_patch.PIN,
        extract=screen_inputs.EXTRACT,
        listeners=len(ears),
        original=records[0],
        blind=records[1],
        held=records[2],
        scope="One-write signs, outward polarities and cyclic orders. Squares in name-pair order, null between components.",
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=2))
