"""Census native polarization components on every cell of the L6 USB board."""

import json
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
from collections import deque
from apparatus import HERE, SEAMS, digest
from formation import USB, input_file
from predict import archive_json
from model.experiments.mamenas_visser_formation.reader import peer


def material():
    L = 6
    c = 20 * 4**L
    cfg = archive_json("protocol.json")
    gates = np.fromfile(input_file("L6.gates"), np.uint8).reshape(c, 3)
    raw = np.fromfile(input_file("L6.internal"), np.uint8).reshape(c, 9)
    words = raw[:, 0].astype(int) + 256 * raw[:, 1].astype(int)
    sector = ((words[:, None] >> np.arange(12)) & 1).ravel().astype(np.uint8)
    other = np.array(
        [peer(cfg, L, i, j) for i in range(c) for j in range(3)], np.int32
    ).reshape(c, 3, 2)
    cell = np.arange(c)[:, None]
    nb = other[:, :, 0]
    assert np.all(gates[nb, other[:, :, 1]] == (gates >> 4) | ((gates & 15) << 4))
    select = cell < nb
    ext = np.c_[
        (12 * cell + (gates & 15))[select], (12 * nb + (gates >> 4))[select]
    ].astype(np.int32)
    ins = (
        12 * np.arange(c, dtype=np.int32)[:, None, None] + np.array(SEAMS, np.int32)
    ).reshape(-1, 2)
    edges = np.concatenate((ins, ext))
    return sector, edges, nb, ext


def ball(nb, root, lim):
    seen = {int(root): 0}
    pending = deque([int(root)])
    while pending:
        p = pending.popleft()
        if seen[p] >= lim:
            continue
        for v in nb[p]:
            v = int(v)
            if v not in seen:
                seen[v] = seen[p] + 1
                pending.append(v)
    return seen


def census():
    sector, edges, nb, ext = material()
    N = len(sector)
    same = edges[sector[edges[:, 0]] == sector[edges[:, 1]]]
    graph = coo_matrix((np.ones(len(same), np.uint8), same.T), shape=(N, N)).tocsr()
    groups, labels = connected_components(graph, directed=False)
    parts = np.argsort(labels, kind="stable")
    cuts = np.r_[0, np.cumsum(np.bincount(labels))]
    large = []
    eligible = 0
    reaching = 0
    best = None
    max_span = 0
    for k in np.flatnonzero(np.diff(cuts) >= 13):
        ports = parts[cuts[k] : cuts[k + 1]]
        cells = np.unique(ports // 12)
        if len(cells) < 13:
            continue
        eligible += 1
        hit = False
        for root in cells:
            # Every pair has a path in the component. Its board distance
            # cannot exceed the component's number of participating cells minus one.
            seen = ball(nb, root, len(cells) - 1)
            d = np.array([seen[int(v)] for v in cells])
            max_span = max(max_span, int(d.max()))
            if d.max() < 12:
                continue
            hit = True
            src = int(ports[np.searchsorted(ports, 12 * root)])
            targets = cells[d == min(d[d >= 12])]
            dst = int(ports[np.searchsorted(ports, 12 * targets[0])])
            key = (src, int(min(d[d >= 12])), dst)
            if best is None or key < best[0]:
                best = (key, ports.copy())
        reaching += int(hit)
        large.append(int(len(cells)))
    info = dict(
        level=6,
        cells=len(nb),
        ports=N,
        components=groups,
        components_with_13_cells=eligible,
        components_with_12_link_pair=reaching,
        largest_component_cells=max(large, default=0),
        max_unguided_separation_in_large_components=max_span,
        selected=None
        if best is None
        else dict(
            sender=best[0][0],
            distance=best[0][1],
            receiver=best[0][2],
            component_ports=best[1].tolist(),
        ),
        sha256={s: digest(USB / s) for s in ("L6.gates", "L6.internal")},
    )
    return info


if __name__ == "__main__":
    import sys

    info = census()
    fname = HERE / "wide_geometry.json"
    if "--write" in sys.argv:
        fname.write_text(json.dumps(info, indent=2) + "\n")
    else:
        assert info == json.loads(fname.read_text())
    print(
        {k: v for k, v in info.items() if k not in ("selected", "sha256")}, flush=True
    )
    if info["selected"]:
        print(
            "Selected",
            info["selected"]["sender"],
            info["selected"]["receiver"],
            len(info["selected"]["component_ports"]),
            flush=True,
        )
