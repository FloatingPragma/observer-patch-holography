"""Observer 0 compares a pair from the first opening at 0–4. Every active pivot offered."""

import argparse
import cmath
import json
from pathlib import Path
from functools import cache

import networkx as nx

from ....reciprocal_seam import RELEASE
from ...runner import check
from ..tie_sphere.study import PINS, SEED, chart
from .release import apparatus, partner, launch, sweep, OFFSET
from . import winding

OUT = Path(__file__).with_name("result.json")


@cache
def electric(f):
    return sum((x - OFFSET) ** 2 for x in f)


def read(data, v):
    g, slots, *_ = data
    dist = nx.single_source_shortest_path_length(g, 0)
    ans = dict(total=0.0, odd=0.0, far=0.0, far_odd=0.0, work=0.0, near_source=0.0)
    for w, a in v.items():
        u, c, f = w
        assert g.has_edge(u, c)
        p = abs(a) ** 2
        j = (p - (a.conjugate() * v.get(partner(w, slots), 0)).real) / 2
        far = min(dist[u], dist[c]) >= 3
        ans["total"] += p
        ans["odd"] += j
        ans["far"] += int(far) * p
        ans["far_odd"] += int(far) * j
        ans["work"] += p * electric(f) / 18
        ans["near_source"] += p * int(0 in (u, c) or 4 in (u, c))
    assert abs(ans["total"] - 1) < 1e-11
    return {k: round(x, 11) for k, x in ans.items()}


def study(data, sign=-1, phase=False, stop=6, whole=False, equal=False, peer=4):
    v = launch(data, sign=sign, peer=peer)
    rows = [read(data, v)]
    for _ in range(stop):
        v = sweep(data, v, whole=whole, equal=equal)
        if phase:
            v = {w: a * cmath.exp(-1j * electric(w[2]) / 108) for w, a in v.items()}
        rows.append(read(data, v))
    return rows


def run(mounted=False):
    data = apparatus(mounted)
    g, slots, f, arms, order = data
    winding.stations(chart()[0])
    return dict(
        level=1,
        seed=SEED,
        release=RELEASE,
        manifest_sha256=PINS[1][0],
        archive_sha256=PINS[1][1],
        arms=arms,
        active_edges=len(g.edges),
        active_sites=len(g),
        triples_per_pass=len(order),
        before=sum((i - OFFSET) ** 2 for i in f) / 18,
        bare=study(data),
        reversed_sign=study(data, sign=1),
        whole=study(data, whole=True),
        dwell=study(data, phase=True),
        equal=study(data, equal=True),
        equal_03=study(data, equal=True, peer=3),
        winding=winding.report(),
        loop_dwell=winding.dwell(),
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--mounted", action="store_true")
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    result = run(args.mounted)
    if args.write:
        OUT.write_text(json.dumps(result, indent=2) + "\n")
    check(result, json.loads(OUT.read_text()))
    for name in ("bare", "reversed_sign", "whole", "dwell", "equal", "equal_03"):
        print(name, result[name][-1])
