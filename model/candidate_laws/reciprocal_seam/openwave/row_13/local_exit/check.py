"""Locality test on the exact Level 1 release spectrum."""

import argparse
from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product
from pathlib import Path
import json

import networkx as nx
import numpy as np

from ....electric import swap_term, CHARGE_THIRDS
from ..free_threshold import search
from ..work_record.energy_reference.check import energy_lines, BOTTOM

HERE = Path(__file__).resolve().parent


def shell(m, launch, patterns, k):
    # Complete graph on the equal-energy charge patterns, retaining only
    # transitions that change at most k gradient entries.
    a, b = map(list, zip(*sorted(m.graph.edges)))
    A = m.exact[a, :] - m.exact[b, :]
    E = np.stack(
        [A[:, z].sum(axis=1) - 3 * A[:, lower].sum(axis=1) for z, lower in patterns]
    )
    start = patterns.index(launch)
    seen = {start}
    todo = [start]
    while todo:
        x = todo.pop()
        for y in np.flatnonzero(np.count_nonzero(E - E[x], axis=1) <= k):
            if y not in seen:
                seen.add(y)
                todo.append(y)
    return {patterns[i] for i in seen}


def components(g, triples, config, p):
    z, lower = map(set, config)
    up = [e for e in triples if len(e & z) == 2 and not e & lower]
    down = [e for e in triples if len(e & z) == 2 and len(e & lower) == 1]
    best = 0
    for x, y, t in product(up if p else down, down, up):
        sites = x | y | t
        if len(sites) == 9:
            best = max(best, nx.number_connected_components(g.subgraph(sites)))
    return best


def analyse(m, r, launches, hits, p):
    g = m.graph
    triples = {frozenset((x, y, z)) for x in g for y, z in combinations(g[x], 2)}
    counts = Counter()
    for launch, Y in zip(launches, hits, strict=True):
        assert m.work(launch) < BOTTOM
        assert shell(m, launch, Y, 4) == {launch}
        states = shell(m, launch, Y, 5)
        other = [y for y in states if set(y[0]) - set(r["sites"][:9])]
        n = max((components(g, triples, y, p) for y in other), default=0)
        assert n < 3
        counts["width5_moved"] += bool(other)
        counts["width5_moved_and_split"] += n == 2
        counts["no_charge_change_three_possible"] += (
            components(g, triples, launch, p) == 3
        )
    tail = F(r["residual_radius"]) ** 2 / (18 * BOTTOM)
    return dict(counts=counts, tail_upper_in_1e10=-((-tail * 10**10) // 1))


def pack(q):
    return tuple(tuple(sorted(i for i, x in q.items() if x == v)) for v in (1, -3))


def execute(g, q, paths, potential):
    """Check net flux of a word of enrolled swaps against a compact gradient."""
    labels = {i: {0: 4, 1: 1, -3: 5}[q[i]] if i in q else 0 for i in g}
    flux = dict.fromkeys(sorted(g.edges), 0)
    for path in paths:
        moves = list(zip(path, path[1:]))
        for u, v in moves + moves[-2::-1]:
            a, b = sorted((u, v))
            step = swap_term(labels[a], labels[b], flux[a, b])
            labels[a], labels[b], flux[a, b] = step.left, step.right, step.flux
    assert all(
        delta == potential.get(i, 0) - potential.get(j, 0)
        for (i, j), delta in flux.items()
    )
    assert (
        2 * sum(q.get(i, 0) * v for i, v in potential.items())
        + sum(x * x for x in flux.values())
        == 0
    )
    return {i: CHARGE_THIRDS[k] for i, k in labels.items() if k}


def pieces(g, q, groups):
    assert all(
        nx.is_connected(g.subgraph(t)) and sum(q[i] == 1 for i in t) == 2
        for t in groups
    )
    return nx.number_connected_components(g.subgraph(sum(groups, [])))


def trials(g, m, r, p):
    # Alternative chart placement shares the inventory, group weights and probe class.
    alt = [71, 69, 30, 31, 29, 17, 18, 28, 1, 19]
    counts = Counter()
    witness = None
    for j, row in enumerate(r["rows"]):
        original = dict(zip(r["sites"], row["q"], strict=True))
        q = dict(zip(alt, row["q"], strict=True))
        assert pieces(g, q, [alt[:3], alt[3:6], alt[6:9]]) == 1
        if q[71] == -3:
            altout = execute(g, q, [[69, 71, 68, 34], [71, 68]], {71: 1, 68: -1})
            assert m.work(pack(q)) == m.work(pack(altout))
            assert nx.number_connected_components(g.subgraph(set(altout) - {19})) > 1
            counts["three_edge_control"] += 1
        assert all(i not in original for i in [34, 68, 71, 69])
        # Five changed edges. A second zero reading may be an occupied upper.
        if (
            original[9] == -3
            and all(original[j] == 1 for j in (6, 37, 11))
            and original[10] == 0
        ):
            moved = execute(
                g, original, [[9, 11], [6, 9, 11, 8], [37, 9, 11, 10]], {9: 1, 11: -1}
            )
            assert moved[8] == 1 and m.work(pack(moved)) == m.work(pack(original))
            counts["five_edge_colour"] += 1

        # A one-owner change to the occupied set admits a vacant-pair gate.
        near = [6, 7, 9, 10, 11, 36, 37, 39, 78, 38]
        raw = dict(zip(near, row["q"], strict=True))
        assert pieces(g, raw, [near[:3], near[3:6], near[6:9]]) == 1
        assert 20 in original and 79 not in original and 39 in original
        if raw[37] == -3 and raw[9] == 1:
            moved = execute(
                g, raw, [[37, 78], [39, 37, 78, 79], [9, 37, 78, 20]], {37: 1, 78: -1}
            )
            assert pieces(g, moved, [[6, 7, 20], [10, 11, 36], [78, 79, 37]]) == 2
            assert m.work(pack(moved)) == m.work(pack(raw))
            counts["five_edge_control"] += 1
        if original[10] != -3:
            continue
        # Fixed middle group translated via 13. 13 returns, all other labels carried.
        q = execute(
            g,
            original,
            [[10, 13, 33], [11, 10, 13, 33, 35], [36, 10, 13, 33, 74]],
            {10: 1, 33: -1},
        )
        first = r["sites"][:3]
        groups = [first, [33, 35, 74], [37, 39, 78]]
        assert pieces(g, q, groups) == 2
        assert m.work(pack(original)) == m.work(pack(q))
        counts["six_edge_middle_split"] += 1
        if p:
            if q[78] != 0:
                continue
            q = execute(g, q, [[78, 79, 77, 38]], {})
            groups[2] = [37, 39, 38]
        else:
            if q[6] != -3:
                continue
            q = execute(
                g, q, [[6, 7, 4], [9, 6, 7, 4, 0], [20, 6, 7, 4, 8]], {6: 1, 4: -1}
            )
            groups[0] = [4, 8, 0]
        assert pieces(g, q, groups) == 3 and len(q) == 10
        assert m.work(pack(original)) == m.work(pack(q))
        counts["six_edge_three"] += 1
        if witness is None:
            witness = dict(input_index=j, groups=groups, gradient=str(m.work(pack(q))))
    assert witness
    return dict(words=counts, example=witness)


def run(archive=False):
    data, g = search.work.source(archive)
    m = search.work.Meter(g)
    _, digest = energy_lines(g, m)
    launches = list(search.shots(data))
    n, k, matches = search.compare(m, launches)
    out = dict(
        release=data["release"],
        manifest_sha256=search.work.MANIFEST,
        source_sha256=search.work.HASH,
        lines_sha256=digest,
        tags=n,
        screened=k,
    )
    for p, name in enumerate(("neutral", "positive")):
        ii = slice(p * 81, p * 81 + 81)
        out[name] = analyse(m, data[name], launches[ii], matches[ii], p)
        out[name]["gates"] = trials(g, m, data[name], p)
    return out


if __name__ == "__main__":
    cmd = argparse.ArgumentParser()
    cmd.add_argument("--write", action="store_true")
    cmd.add_argument("--archive", action="store_true")
    opt = cmd.parse_args()
    result = run(opt.archive)
    path = HERE / "receipt.json"
    if opt.write:
        path.write_text(json.dumps(result, indent=2) + "\n")
    assert result == json.loads(path.read_text())
    print("Verified both local support bounds.")
