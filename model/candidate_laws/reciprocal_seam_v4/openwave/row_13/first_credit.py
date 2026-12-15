"""The first idle price on an undisturbed double opening."""

import json
from pathlib import Path

import numpy as np

from . import dipole_split as d

OUT = Path(__file__).with_suffix(".json")
G = np.pi * 27


def pieces(g, side, init):
    """Return the joint lower eigenspace of the two initially active factors."""
    charge = (g.data[-1] ** 2).sum(1) + 18 * (side == "P")
    z = init.copy()
    deltas = []
    for k in (2, 6):
        swap, peer = g.gates[k]
        delta = charge - charge[peer]
        perm = (swap @ z.reshape(-1, 2)).reshape(z.shape)
        diff = delta[:, None, None] / 2
        z = (z - (diff * z - G * perm) / np.hypot(diff, G)) / 2
        deltas.append(delta)
    tags = np.column_stack((2 * charge - sum(deltas), np.sort(abs(np.array(deltas)).T)))
    return tags, z


def arrival(side, slots):
    panel = d.launch.n.pair
    src = panel.N_PHASE if side == "N" else panel.P_PHASE
    data, init = panel.lines(side, json.loads(src.read_bytes()))
    g, _ = d.t.f.panel(side)
    np.testing.assert_array_equal(data[0], g.data[0])
    state, start = d.t.extension(g, side)
    w, _, _, cuts = state
    tags, z = pieces(g, side, init)
    unique = np.unique(tags, axis=0)
    energy = unique[:, 0] / 2 + 2 * G - np.hypot(unique[:, 1:] / 2, G).sum(1)
    low = unique[energy <= 16]
    low_mask = np.any(np.all(tags[:, None] == low, axis=2), axis=1)
    columns = [init, z * low_mask[:, None, None]]
    v = np.zeros((len(w), 5, 2 * len(columns)), complex)
    v[start] = np.concatenate(columns, axis=2)
    eye = np.eye(5)
    even = np.linalg.multi_dot([(eye + g.signs[i]) / 2 for i in (0, 2, 4)])
    row = np.argmax(np.diag(even))
    sign = even[row] / np.sqrt(even[row, row])
    tr = [(eye + s - 1j * (eye - s)) / 2 for s in g.signs]
    gates = [d.t.m.gate(k, state, tr) for k in range(11)]
    price = (cuts**2).sum(1)
    phase = np.exp(-1j * price / 108)[:, None, None]
    for j in range(12):
        step = 1 + j % 7
        if slots[443] == step:
            assert not v[w[:, 0] != 0].any()
        v *= phase
        for k in np.flatnonzero(slots[444:] == step):
            gates[k](v)
    x, _ = d.charge(w)
    both = (x[:, 3] - x[:, 2] > 1) & (x[:, 6] - x[:, 5] > 1)
    group = d.t.groups(w, 4 if side == "N" else 5)[1 if side == "N" else 2]
    keep = group & both & (w[:, 4] == 0) & (w[:, 8] == 0) & (x[:, 6] == 453)
    return unique, energy, w[keep], price[keep], sign @ v[keep]


def run(side, slots):
    unique, energy, w, price, signal = arrival(side, slots)

    def window(mask):
        free, lower = np.split(signal[mask], 2, axis=1)
        return {
            key: d.t.facts(z.conj().T @ z)
            for key, z in (("free", free), ("low", lower), ("high", free - lower))
        }

    return dict(
        initial_classes=len(unique),
        low_signatures=unique[energy <= 16].tolist(),
        next_price=round(float(energy[energy > 16].min()), 9),
        final_words=w[price == 15].tolist(),
        fifteen=window(price == 15),
        through_twenty=window(price <= 20),
    )


def report():
    homes, slots = d.launch.n.chart()
    return dict(
        manifest=json.loads(d.OUT.read_bytes())["manifest"],
        holders=homes[444:],
        stopped_after=12,
        scale=d.launch.SCALE,
        **{key: run(key, slots) for key in "NP"},
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")
