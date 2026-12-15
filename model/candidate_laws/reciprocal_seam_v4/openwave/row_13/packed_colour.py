"""Can both gaps reach two at the price floor without in-flight records?"""

import json
from pathlib import Path

import numpy as np

from . import wider_gaps as old

t = old.first.d.t
OUT = Path(__file__).with_suffix(".json")
SCALE = 10**15
LEFT = 438


def cone(slots):
    """Intersect forward reach on layouts with backwards terminal support."""
    occupied = {
        tuple(i for i in range(446, 456) if i != hole) for hole in range(446, 456)
    }
    ops = []
    support = [occupied]
    appearances = []
    for n in range(1, 27):
        for j in [None, *np.flatnonzero(slots[LEFT - 1 :] == 1 + (n - 1) % 7)]:
            k = None if j is None else int(j + LEFT - 1)
            ops.append((n, k))
            if k is not None:
                if k == LEFT - 1:
                    assert all(p[0] > LEFT for p in occupied)
                occupied = occupied | {old.swap(p, k) for p in occupied}
            support.append(occupied)
        appearances.append(sum(p[3] - p[2] >= 3 and p[6] - p[5] >= 3 for p in occupied))
    assert old.END in support[-1]
    support[-1] = {old.END}
    for i in reversed(range(len(ops))):
        k = ops[i][1]
        s = support[i + 1]
        support[i] = support[i] & (s if k is None else s | {old.swap(p, k) for p in s})
    return ops, support, appearances


def propagate(side, ops, support):
    panel = old.first.d.launch.n.pair
    src = panel.N_PHASE if side == "N" else panel.P_PHASE
    data, init = panel.lines(side, json.loads(src.read_bytes()))
    g, _ = t.f.panel(side)
    np.testing.assert_array_equal(data[0], g.data[0])
    turns = [(np.eye(5) + s - 1j * (np.eye(5) - s)) / 2 for s in g.signs]
    body = np.unique(data[0][data[0] != 0].reshape(-1, 9), axis=0)
    stride = 6 ** np.arange(455 - LEFT, -1, -1, dtype=np.int64)
    codes = data[2]
    y = init
    for i, (n, k) in enumerate(ops):
        p = support[i]
        if k is not None:
            p = p | {old.swap(a, k) for a in p}
        w = np.zeros((len(p), len(body), len(stride)), dtype=np.int64)
        for block, layout in zip(w, sorted(p), strict=True):
            block[:, np.array(layout) - LEFT] = body
        w = w.reshape(-1, len(stride))
        w = w[(w @ stride).argsort()]
        cuts = np.array(t.m.Q)[w].cumsum(axis=1) - 3 * (side == "P")
        new = w @ stride
        j = codes.searchsorted(new)
        j = np.minimum(j, len(codes) - 1)
        found = codes[j] == new
        v = np.zeros((len(new), 5, init.shape[2]), dtype=complex)
        v[found] = y[j[found]]
        if k is None:
            v *= np.exp(-1j * (cuts**2).sum(1) / 108)[:, None, None]
        elif k >= LEFT:
            t.m.gate(k - LEFT, (w, stride, new, cuts), turns)(v)
        y, codes = v, new
    eye = np.eye(5)
    even = np.linalg.multi_dot([(eye + g.signs[i]) / 2 for i in (0, 2, 4)])
    return w, y, even, g.det


def probes(h):
    p = t.f.cuts.s.probes()
    return np.rint(SCALE * np.diag(p.conj().T @ h @ p).real).astype(np.int64).tolist()


def report():
    hosts, slots = old.first.d.launch.n.chart()
    ops, support, counts = cone(slots)
    manifest = json.loads(old.OUT.read_bytes())["manifest"]
    out = dict(
        manifest=manifest,
        scale=SCALE,
        occupied=old.END,
        homes=[hosts[i] for i in old.END],
        two_gaps_per_stop=counts,
    )
    for side in "NP":
        w, y, even, det = propagate(side, ops, support)
        ends = (w[:, 443 - LEFT] == 1) & (w[:, 455 - LEFT] == 1)
        tags = t.groups(w, 4 if side == "N" else 5)[1 if side == "N" else 2]
        price = 16 if side == "N" else 7
        cost = np.array([old.price(row) for row in w])
        assert min(cost[tags]) == price

        def read(mask):
            v = y[mask]
            return dict(
                layout=probes(t.gram(v)),
                even=probes(t.gram(even @ v)),
                alternating=probes(t.gram(det @ v)),
            )

        out[side] = dict(
            price=price,
            all_prices=read(ends & tags),
            least=read(ends & tags & (cost == price)),
        )
    return out


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")
