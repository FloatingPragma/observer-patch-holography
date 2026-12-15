"""Mixed source work and first same-charge tag arrivals on the Level 4 path."""

from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path

import networkx as nx
import numpy as np
from scipy.linalg import expm

from ...dynamics import Sector, WORK_PER_PHASE
from . import folded_price as fp

k = fp.k
OUT = Path(__file__).with_suffix(".json")
SITES = range(2, 10)


def guide(links, tag):
    order = sorted(k.EDGES, key=links.__getitem__)
    stock = dict.fromkeys(k.PATH, 0)
    stock[k.PATH[0]] = 5
    stock[k.PATH[2]] = tag
    fields = {e: int(i >= 2) for i, e in enumerate(k.EDGES)}
    s = Sector(order, stock, [fields[e] for e in order])
    assert [{order[i] for i in layer} for layer in s.layers] == [
        set(k.EDGES[::2]),
        set(k.EDGES[1::2]),
    ]
    g = nx.Graph(sorted(links))
    g.remove_edges_from(k.EDGES)
    demand = dict.fromkeys(g, 0) | {1: 1, 2: 1}
    demand.update(zip(s.owners, s.exterior, strict=True))
    ext = {}
    for a, b in reversed(list(nx.bfs_edges(g, 0, sort_neighbors=sorted))):
        if demand[b]:
            ext[b, a] = demand[b]
            demand[a] += demand[b]
    assert demand[0] == 0
    words = np.array(s.words)[:, [s.owners.index(h) for h in k.PATH]]
    for w, flux in zip(words, s.fluxes, strict=True):
        net = dict.fromkeys(g, 0)
        for (a, b), v in (ext | dict(zip(order, flux, strict=True))).items():
            net[a] += v
            net[b] -= v
        assert {h: v for h, v in net.items() if v} == {
            1: 1,
            2: 1,
            k.PATH[list(w).index(5)]: -3,
            k.PATH[list(w).index(tag)]: 1,
        }
    return s, words, sorted([a, b, v] for (a, b), v in ext.items())


def panel(s, words):
    anchors = (0, 11)
    initial = np.zeros((len(words), 2 * len(SITES)))
    for c, (a, x) in enumerate((a, x) for a in anchors for x in SITES):
        initial[(words[:, a] == 5) & (words[:, x] > 0), c] = 1
    assert np.all(initial.sum(axis=0) == 1)
    prices = np.array(
        [s.work(v, s.layers[0])["total"] / WORK_PER_PHASE for v in initial.T]
    ).reshape(2, -1)
    gates = [expm(-1j * s._generator(layer)) for layer in s.layers]
    trials = initial
    rates = []
    for n in range(9):
        # Receiver reports colour 1 alone. A colour 2 launch is the null.
        rates.append(
            (abs(trials.T) ** 2 @ (words[:, SITES] == 1)).reshape(
                2, len(SITES), len(SITES)
            )
        )
        trials = gates[n % 2] @ trials
    samples = []
    for x, y in combinations(SITES, 2):
        for a, i, j in ((0, x, y), (1, y, x)):
            samples.append([round(r[a, i - 2, j - 2], 12) for r in rates])
    # Distinct labels share one exchange price on a common cell.
    cross = []
    for i in range(0, 12, 2):
        row = []
        for j in range(1, 12, 2):
            v = ((words[:, i] == 5) & (words[:, j] > 0)).astype(float)
            assert v.sum() == 1
            work = s.work(v, s.layers[0])
            row.append(
                [round(work[p] / WORK_PER_PHASE, 12) for p in ("total", "exchange")]
            )
        cross.append(row)
    return dict(prices=np.round(prices, 12).tolist(), reports=samples, cross=cross)


def read():
    links = k.c.waves.wiring(False)
    s, w, ext = guide(links, 1)
    nominal = panel(s, w)
    control, n, ex = guide(links, 2)
    assert ex == ext
    null = panel(control, n)
    assert null["prices"] == nominal["prices"] and not np.any(null["reports"])
    link = s.edges.index(k.EDGES[7])
    s.electric += np.array([f[link] ** 2 for f in s.fluxes]) / 216
    return dict(
        manifest_sha256=k.c.waves.step.PIN,
        folded_sha256=sha256(fp.OUT.read_bytes()).hexdigest(),
        holders=list(k.PATH),
        exterior=ext,
        nominal=nominal,
        tag2_max=max(map(max, null["reports"])),
        changed=panel(s, w),
    )


if __name__ == "__main__":
    print(json.dumps(read(), separators=(",", ":"), allow_nan=False))
