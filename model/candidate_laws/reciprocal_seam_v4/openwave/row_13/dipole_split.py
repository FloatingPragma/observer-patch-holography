"""Separate three groups at fixed exterior, cancel the applied-field work."""

import json
from pathlib import Path

import numpy as np

from . import tagged_open as launch

t = launch.t
OUT = Path(__file__).with_suffix(".json")
SHIFT = 10
GROW = 3
FIRST = 424


def free(side, slots):
    """Unmonitored from before A through E on the second sweep."""
    src = launch.n.pair.N_PHASE if side == "N" else launch.n.pair.P_PHASE
    data, init = launch.n.pair.lines(side, json.loads(src.read_bytes()))
    g, _ = t.f.panel(side)
    np.testing.assert_array_equal(data[0], g.data[0])
    state, start = t.extension(g, side)
    w, _, _, cuts = state
    eye = np.eye(5)
    even = np.linalg.multi_dot([(eye + g.signs[i]) / 2 for i in (0, 2, 4)])
    tr = [(eye + s - 1j * (eye - s)) / 2 for s in g.signs]
    gates = [t.m.gate(k, state, tr) for k in range(11)]
    phase = np.exp(-1j * (cuts**2).sum(1) / 108)[:, None, None]
    v = np.zeros((len(w), 5, 2), complex)
    v[start] = init
    for j in range(12):
        step = 1 + j % 7
        if slots[443] == step:
            assert not v[w[:, 0] != 0].any()
        v *= phase
        for k in np.flatnonzero(slots[444:] == step):
            gates[k](v)
    np.testing.assert_allclose(t.gram(v), np.eye(2), atol=3e-12, rtol=0)
    return w, v, even


def charge(words):
    pos = np.nonzero(words)[1].reshape(-1, 9) + 444
    labels = words[words != 0].reshape(-1, 9)
    return pos, np.asarray(t.m.Q)[labels]


def move(pos, q, side):
    groups = q.reshape(-1, 3, 3).sum(axis=2)
    centre = pos - SHIFT
    delta = (
        GROW * (groups[:, 0] - groups[:, 2]) // 3
        if side == "P"
        else np.zeros(len(pos), int)
    )
    wide = centre + delta[:, None] + GROW * np.repeat([-1, 0, 1], 3)
    assert wide.min() >= FIRST and wide.max() <= 455 and np.all(np.diff(wide) > 0)
    return groups, centre, wide


def price(p, q, side):
    cuts = np.zeros((len(p), 32), dtype=int)
    cuts[np.arange(len(p))[:, None], p - FIRST] = q
    cuts = cuts.cumsum(axis=1) - 3 * (side == "P")
    assert not cuts[:, -1].any()
    return (cuts[:, :-1] ** 2).sum(1)


def run(side, slots):
    w, v, even = free(side, slots)
    pos, q = charge(w)
    groups, centre, wide = move(pos, q, side)
    stage = price(centre, q, side) - price(pos, q, side)
    cost = price(wide, q, side) - price(centre, q, side)
    dip = (q * (wide - centre)).sum(1)
    if side == "P":
        assert not dip.any()
    ends = groups[:, ::2]
    assert np.array_equal(cost, GROW * (ends * (ends - q.sum(1)[:, None])).sum(1))
    split = (
        np.any(v != 0, axis=(1, 2))
        & (pos[:, 3] - pos[:, 2] > 1)
        & (pos[:, 6] - pos[:, 5] > 1)
    )
    rows = []
    for j, group in enumerate(t.groups(w, 4 if side == "N" else 5)):
        active = group & split
        z = np.flatnonzero(active)
        assert len(z) > 0 and np.all(w[z, 4] == 0) and np.all(w[z, 8] == 0)
        assert np.all(pos[z, 3:6] == [449, 450, 451]) and np.all(
            pos[z, 6:] == [453, 454, 455]
        )
        assert len(set(cost[z])) == 1 and len(set(dip[z])) == 1
        rows.append(
            dict(
                minority=j + 1,
                charge=groups[z[0]].tolist(),
                shift=(wide[z[0], ::3] - centre[z[0], ::3]).tolist(),
                dipole_change=int(dip[z[0]]),
                rungs=int(cost[z[0]]),
                frequency=t.facts(t.gram(even @ v[z])),
                weak_centre=t.facts(t.gram(even @ v[active & (w[:, 6] != 1)])),
            )
        )

    def mean(a):
        return t.facts(
            v.reshape(-1, 2).conj().T @ (v * a[:, None, None] / 108).reshape(-1, 2)
        )

    return dict(
        tagged=rows,
        stage_rungs=np.unique(stage).tolist(),
        mean_open=mean(cost),
        mean_including_stage=mean(stage + cost),
        histogram=[
            dict(rungs=int(u), frequency=t.facts(t.gram(v[cost == u])))
            for u in np.unique(cost)
        ],
    )


def report():
    homes, slots = launch.n.chart()
    assert max(slots[FIRST - 1 :]) <= 4
    return dict(
        manifest=json.loads(launch.OUT.read_bytes())["manifest"],
        use_after=12,
        holders=homes[FIRST:],
        scale=t.UNIT,
        **{s: run(s, slots) for s in "NP"},
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")
