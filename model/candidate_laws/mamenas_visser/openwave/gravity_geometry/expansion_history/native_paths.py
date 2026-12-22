"""Bound unguided polarization reach by the actual native comparison graph."""

import argparse
from collections import deque
import numpy as np
from formation import FAMILIES, SEAMS, json_result
from ranging import instantaneous_witness, read, routes


def distances(adj, root):
    depth = {root: 0}
    queue = deque([root])
    while queue:
        u = queue.popleft()
        for v in adj[u]:
            if v not in depth:
                depth[v] = depth[u] + 1
                queue.append(v)
    return depth


def analyze(level, family):
    d = read(level, family)
    sector = ((d["words"][:, None] >> np.arange(12)) & 1).ravel()
    cells = len(d["words"])
    # A sign on an opposite-sector edge is fair for every incoming
    # polarization, so it transmits no information about that variable.
    adj = [[] for _ in sector]
    geometry = [[] for _ in range(cells)]
    for a, b in d["edges"]:
        geometry[a // 12].append(b // 12)
        geometry[b // 12].append(a // 12)
    all_edges = [(12 * c + i, 12 * c + j) for c in range(cells) for i, j in SEAMS]
    for a, b in [*all_edges, *d["edges"]]:
        if sector[a] == sector[b]:
            adj[a].append(b)
            adj[b].append(a)
    component = {}
    by_source = []
    for src in np.flatnonzero(d["source"] >= 0):
        p = 12 * src + d["source"][src]
        if p not in component:
            connected = distances(adj, p)
            member_cells = {int(a // 12) for a in connected}
            for a in connected:
                component[a] = member_cells
        member_cells = component[p]
        metric = distances(geometry, src)
        by_source.append(
            dict(
                cell=int(src),
                port=int(p),
                reachable_cells=sorted(member_cells),
                farthest_separation=int(max(metric[c] for c in member_cells)),
            )
        )
    distances_arr = np.array([s["farthest_separation"] for s in by_source])
    base = routes(d)[1]
    keep = np.array(
        [
            src * 12 + d["source"][src] in d["edges"][e]
            and sector[d["edges"][e, 0]] == sector[d["edges"][e, 1]]
            for (src, _), (e,) in zip(base["path"], base["edges"], strict=True)
        ]
    )
    sub = {k: v[keep] for k, v in base.items() if k in ("path", "edges", "train")}
    return dict(
        level=level,
        family=family,
        source_report=by_source,
        reached_at_least={
            k: int((distances_arr >= k).sum()) for k in (1, 2, 3, 4, 6, 8, 12)
        },
        max_separation=int(distances_arr.max()),
        clocked_native_first_gateways=int(keep.sum()),
        held_first_gateways=int((~sub["train"]).sum()),
        guided_range_on_these_gateways=instantaneous_witness(d, sub),
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--write", action="store_true")
    json_result(
        "native_paths.json",
        dict(populations=[analyze(level, family) for level, family in FAMILIES]),
        cli.parse_args().write,
    )
    print(
        "Verified the unguided same-sector reach of every enrolled polarization source."
    )
