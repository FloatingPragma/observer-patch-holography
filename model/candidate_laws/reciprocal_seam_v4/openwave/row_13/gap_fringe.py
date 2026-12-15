"""Internal weak-position beats in the freely opened middle triple."""

import json
from pathlib import Path

import numpy as np

from . import tagged_open as release

t = release.t
OUT = Path(__file__).with_suffix(".json")


def compare(centre, side):
    """±1 or 0, with all misses contributing zero. Compare the same spectators."""
    c, a = centre.reshape(-1, 2), side.reshape(-1, 2)
    cross = c.conj().T @ a
    return dict(
        x=t.facts(cross + cross.conj().T),
        y=t.facts(-1j * (cross - cross.conj().T)),
        accepted=t.facts(t.gram(c) + t.gram(a)),
    )


def run(label, slots):
    src = release.n.pair.N_PHASE if label == "N" else release.n.pair.P_PHASE
    data, init = release.n.pair.lines(label, json.loads(src.read_bytes()))
    g, _ = t.f.panel(label)
    np.testing.assert_array_equal(data[0], g.data[0])
    state, start = t.extension(g, label)
    w, stride, codes, cuts = state
    eye = np.eye(5)
    even = np.linalg.multi_dot([(eye + g.signs[i]) / 2 for i in (0, 2, 4)])
    turns = [(eye + s - 1j * (eye - s)) / 2 for s in g.signs]
    gates = [t.m.gate(k, state, turns) for k in range(11)]
    phase = np.exp(-1j * (cuts**2).sum(1) / 108)[:, None, None]
    groups = t.groups(w, 4 if label == "N" else 5)
    v = np.zeros((len(w), 5, 2), complex)
    v[start] = init
    readings = []
    for n in range(1, 15):
        visit = 1 + (n - 1) % 7
        if slots[443] == visit:
            assert not v[w[:, 0] != 0].any()
        v *= phase
        for k in np.flatnonzero(slots[444:] == visit):
            gates[k](v)
        if n < 12:
            continue
        np.testing.assert_allclose(t.gram(v), eye[:2, :2], atol=3e-12, rtol=0)
        # No readout is fed back into v. Complete gaps at these stops fix the
        # middle block at 449,450,451 and the third vacancy within 444…447.
        opened = (w[:, 4] == 0) & (w[:, 8] == 0) & ((w[:, :4] == 0).sum(1) == 1)
        orders = []
        for order in groups:
            x = np.flatnonzero(opened & order & (w[:, 6] != 1))
            assert len(x) == 36 and (w[x, 5] == 1).all() and (w[x, 7] == 1).all()
            # Weak vs positive exchanges preserve the order of the six positives.
            comparisons = []
            for j in (5, 7):
                dest = codes[x] + (w[x, 6] - 1) * (stride[j] - stride[6])
                y = codes.searchsorted(dest)
                np.testing.assert_array_equal(codes[y], dest)
                assert (opened[y] & order[y]).all()
                comparisons.append(compare(even @ v[x], even @ v[y]))
            orders.append(comparisons)
        readings.append(orders)
    return readings


def report():
    holders, slots = release.n.chart()
    assert max(slots[443:]) <= 4
    return dict(
        manifest=json.loads(release.OUT.read_bytes())["manifest"],
        holders=holders[444:],
        incident_slots=slots[443:].tolist(),
        scale=t.UNIT,
        stops=[12, 13, 14],
        **{label: run(label, slots) for label in "NP"},
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")
