"""Compare positive-colour contacts when the tagged gaps first refill."""

import json
from pathlib import Path

import numpy as np

from . import tagged_repeat as m

OUT = Path(__file__).with_suffix(".json")
t = m.t


def replay(side, slots):
    """Only project the first opening after E12. Stop at the A15/B16 switch."""
    source = m.first.n.pair.N_PHASE if side == "N" else m.first.n.pair.P_PHASE
    data, init = m.first.n.pair.lines(side, json.loads(source.read_bytes()))
    g, _ = t.f.panel(side)
    np.testing.assert_array_equal(data[0], g.data[0])
    state, src = m.chart(g, side, slots)
    w, _, _, cuts = state
    v = np.zeros((len(w), 5, 2), complex)
    v[src] = init
    phase = np.exp(-1j * (cuts**2).sum(1) / 108)[:, None, None]
    eye = np.eye(5)
    tr = [(eye + s - 1j * (eye - s)) / 2 for s in g.signs]
    gates = [m.contact(k, state, g.signs, tr) for k in range(13)]
    even = np.linalg.multi_dot([(eye + g.signs[i]) / 2 for i in (0, 2, 4)])
    places = np.nonzero(w)[1].reshape(-1, 9)
    layout = np.logical_or.reduce(t.groups(w, 4 if side == "N" else 5))
    for i in (2, 5):
        layout &= places[:, i + 1] > places[:, i] + 1
    out = {}
    for count in range(1, 16):
        v *= phase
        for k in np.flatnonzero(slots[m.START :] == (count - 1) % 7 + 1):
            gates[k][0](v)
        if count == 12:
            np.testing.assert_allclose(t.gram(v), np.eye(2), rtol=0, atol=2e-12)
            v[~layout] = 0
            v = even @ v
            out["opening"] = t.gram(v)
            ready = (w[:, np.array([447, 449, 451, 453]) - m.START] == 1).all(axis=1)
            out["ready"] = t.gram(v[ready])
    # Both positive-pair flags commute with each active B16 turn.
    np.testing.assert_allclose(even @ v, v, atol=1e-13, rtol=0)
    left, right = [
        (w[:, k - m.START : k - m.START + 2] == 1).all(axis=1) for k in (447, 451)
    ]
    out.update(
        left=t.gram(v[left]), right=t.gram(v[right]), both=t.gram(v[left & right])
    )
    v[~(left & right)] = 0
    for name, k in (("left_odd", 447), ("right_odd", 451)):
        out[name] = gates[k - m.START][1](v)
    return out


def report():
    holders, slots = m.first.n.chart()
    return dict(
        manifest=json.loads(m.OUT.read_bytes())["manifest"],
        holders=holders[m.START :],
        slots=slots[m.START :].tolist(),
        scale=t.UNIT,
        **{s: {k: t.facts(val) for k, val in replay(s, slots).items()} for s in "NP"},
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")
