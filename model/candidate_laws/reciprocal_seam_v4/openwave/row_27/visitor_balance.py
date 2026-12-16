"""Disjoint frozen exterior accounts, matched in inventory and electric price."""

from itertools import product
import json
from pathlib import Path

import networkx as nx

from ..row_26 import probe_guide as guide

OUT = Path(__file__).with_suffix(".json")
SITES = (2, 3, 4, 5)


def paths(raw, sheet):
    homes, edges = sheet
    names = {r[0]: r[1] for r in raw}
    net = nx.Graph(
        (r[1], names[r[6 + k]])
        for r in raw
        for k in range(3)
        if r[12 + k] != -128 and r[6 + k] in names
    )
    net.remove_nodes_from(homes)
    visitors = [edges[i, 0][0] for i in SITES]
    assert len(set(visitors)) == 4

    # A path of four with the visitor first or second. No other visitor
    # is allowed, even if its spoke will be closed on this launch.
    def options(x):
        def extend(path):
            return sorted(set(net[path[-1]]) - set(visitors) - set(path))

        for y in extend([x]):
            for z in extend([x, y]):
                for w in extend([x, y, z]):
                    yield x, y, z, w
                for w in extend([z, y, x]):
                    yield w, x, y, z

    return next(
        q for q in product(*map(options, visitors)) if len(set().union(*q)) == 16
    )


def account(path, visitor):
    k = path.index(visitor)
    result = {}
    # Label 1 at the visitor puts the one lower at its mirror position.
    for label, lower in [(1, 3 - k), (5, k)]:
        q = [1, 1, 1, 1]
        q[lower] = -3
        flux = [sum(q[:j]) for j in (1, 2, 3)]
        result[str(label)] = flux
    return dict(
        path=path,
        visitor=visitor,
        flux=result,
        price_numerator=sum(e * e for e in result["1"]),
    )


def report():
    data = json.loads(guide.guide.OUT.read_bytes())
    entries = {}
    for name, sheet in guide.registration().items():
        lines = paths(data["rows"][name], sheet)
        entries[name] = {
            str(j): account(p, sheet[1][j, 0][0])
            for j, p in zip(SITES, lines, strict=True)
        }
    return dict(
        manifest=data["manifest"],
        priority=guide.PIN,
        initial_active_flux=0,
        entries=entries,
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=2))
