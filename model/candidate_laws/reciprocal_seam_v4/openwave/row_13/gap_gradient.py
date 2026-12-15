"""A delayed, price-compatible tag and a middle-group work comparison."""

import json
from pathlib import Path

import numpy as np

from . import tagged_repeat as m

OUT = Path(__file__).with_suffix(".json")
BASE = 424
TESTS = ((0, 1), (5, 3), (10, 9), (10, -9), (10, 0))
t = m.t


def permutation(spread, shift):
    """Reversible rearrangement on all slots, including failed layouts."""
    p = np.arange(BASE, 456)

    def move(first, width, distance):
        low = first + min(distance, 0)
        high = first + width + max(distance, 0)
        assert BASE <= low < high <= 456
        region = slice(low - BASE, high - BASE)
        p[region] = np.roll(p[region], distance)

    move(444, 4, -2 * spread)
    move(449, 3, -spread)
    wide = p.copy()
    move(449 - spread, 3, shift)
    return wide - BASE, p - BASE


def squares(words, side):
    q = np.array(t.m.Q)[words]
    e = q.cumsum(axis=1) - 3 * (side == "P")
    assert not e[:, -1].any()
    return (e[:, :-1] ** 2).sum(axis=1)


def run(side, slots):
    path = m.first.n.pair.N_PHASE if side == "N" else m.first.n.pair.P_PHASE
    data, init = m.first.n.pair.lines(side, json.loads(path.read_bytes()))
    g, _ = t.f.panel(side)
    assert np.array_equal(data[0], g.data[0])
    state, src = m.chart(g, side, slots)
    w, _, _, cuts = state
    pos = np.nonzero(w)[1].reshape(-1, 9)
    gap = (pos[:, 3] > pos[:, 2] + 1) & (pos[:, 6] > pos[:, 5] + 1)
    groups = t.groups(w, 4 if side == "N" else 5)
    eye = np.eye(5)
    signs = np.linalg.multi_dot([(eye + g.signs[i]) / 2 for i in (0, 2, 4)])
    tr = [(eye + s - 1j * (eye - s)) / 2 for s in g.signs]
    gate = [m.contact(k, state, g.signs, tr)[0] for k in range(13)]
    phase = np.exp(-1j * (cuts**2).sum(1) / 108)[:, None, None]

    def step(v, n):
        v *= phase
        for k in np.flatnonzero(slots[442:] == 1 + (n - 1) % 7):
            gate[k](v)

    v = np.zeros((len(w), 5, 2), complex)
    v[src] = init
    for n in range(1, 10):
        step(v, n)
    # Compare the complete complex yes amplitudes. No early tag on v.
    early = signs @ v
    early[~(gap & np.logical_or.reduce(groups))] = 0
    for n in range(10, 13):
        step(v, n)
        step(early, n)
    late = signs @ v
    late[~(gap & np.logical_or.reduce(groups))] = 0
    np.testing.assert_allclose(late, early, atol=2e-13, rtol=0)
    np.testing.assert_allclose(t.gram(v), np.eye(2), atol=2e-12, rtol=0)
    live = np.flatnonzero(np.any(v != 0, axis=(1, 2)))
    words = np.pad(w[live], ((0, 0), (442 - BASE, 0)))
    v, late = v[live], late[live]
    raw = squares(words, side)
    tests = []
    for spread, shift in TESTS:
        wide, moved = permutation(spread, shift)
        price = squares(words[:, wide], side)
        after = squares(words[:, moved], side)
        a, b = price - raw, after - price

        def debit(y):
            return t.facts(
                v.reshape(-1, 2).conj().T @ (v * y[:, None, None] / 108).reshape(-1, 2)
            )

        branches = []
        for group in groups:
            z = group[live] & gap[live]
            assert np.all(words[z, 448 - BASE] == 0) and np.all(
                words[z, 452 - BASE] == 0
            )
            changes = np.unique(np.stack([a[z], b[z]], axis=1), axis=0)
            assert len(changes) == 1
            centre = z & (words[:, 450 - BASE] != 1)
            branches.append(
                dict(
                    stroke_units=changes[0].tolist(),
                    frequency=t.facts(t.gram(late[z])),
                    weak_centre=t.facts(t.gram(late[centre])),
                )
            )
        tests.append(
            dict(
                spread=spread,
                shift=shift,
                minority=branches,
                mean_spread=debit(a),
                mean_shift=debit(b),
            )
        )
    return dict(first=t.facts(t.gram(late)), strokes=tests)


def report():
    holders, slots = m.first.n.chart()
    # From E through G no active contact can reach these holders.
    assert max(slots[BASE - 1 :]) <= 4
    return dict(
        manifest=json.loads(m.OUT.read_bytes())["manifest"],
        holders=holders[BASE:],
        incident_slots=slots[BASE - 1 :].tolist(),
        scale=t.UNIT,
        **{s: run(s, slots) for s in "NP"},
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")
