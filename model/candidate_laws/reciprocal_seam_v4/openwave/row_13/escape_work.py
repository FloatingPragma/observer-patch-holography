"""Charge-only split with the measured mean dipole held, on the two mobile guides."""

from itertools import combinations
import json
from pathlib import Path

import numpy as np

from . import neutral_reach as n

OUT = Path(__file__).with_suffix(".json")
SCALE = n.pair.t.UNIT


def orders(side):
    """All orders of six positives and three weak labels. Zero here is an upper."""
    for weak in combinations(range(9), 3):
        for special in weak:
            charges = np.ones(9, int)
            charges[list(weak)] = -3 if side == "N" else 0
            charges[special] = 0 if side == "N" else -3
            yield charges


def lower(side):
    b = int(side == "P")
    s = np.cumsum(list(orders(side)), axis=1)[:, :-1]
    return int((s * (s - b)).sum(1).min())


def word(side, gap, column, high, refund=False):
    """Four disjoint layouts. G is idle on their support."""
    if side == "N":
        trip = [1, 1, -3] if high else [1, -3, 1]
        charges = trip + [1, 0, 1] + ([1, -3, 1] if high else [-3, 1, 1])
        t, end = 0, 455 - 6 * column
    else:
        charges = [1, 1, -3, 1, 0, 1, 0, 1, 1]
        t, end = 20 * high + column, 455
        if refund:
            charges = [0, 1, 1, -3, 1, 1, 0, 1, 1]
    idx = np.arange(9)
    x = end - 8 + idx - gap * (idx < 3) - (gap + t) * (idx < 6)
    # The cut after rank four has s=0 on both matched guides.
    if 43 <= x[0] <= 46:
        x[:4] -= 4
    return x, np.array(charges)


def read(x, charges):
    """S, absolute electric rungs, largest common vacancy gap on qualified cuts."""
    s = np.cumsum(charges)[:-1]
    k = -int(charges.sum())
    lengths = np.diff(x)
    moment = int(s @ lengths + (455 - x[-1]) * (-k))
    energy = int(x[0] * k**2 + ((k + s) ** 2) @ lengths)
    gap = max(
        (
            min(lengths[i], lengths[j]) - 1
            for i, j in combinations(range(8), 2)
            if {s[i] % 3, s[j] % 3} == {1, 2}
        ),
        default=0,
    )
    return moment, energy, int(gap)


def initial(side):
    src = n.pair.N_PHASE if side == "N" else n.pair.P_PHASE
    data, x = n.pair.lines(side, json.loads(src.read_bytes()))
    guide, _ = n.pair.t.f.panel(side)
    for a, b in zip(data, guide.data, strict=True):
        np.testing.assert_array_equal(a, b)
    v = x.reshape(-1, 2)
    k = -3 if side == "P" else 0
    s = (data[3][:, :-1] - k).sum(1)
    launch = v.conj().T @ (guide.generator([2, 6]) @ v)
    moment = v.conj().T @ (np.repeat(s, 5)[:, None] * v)
    return launch, moment, free_sweep(guide, side, x, k)


def free_sweep(guide, side, x, k):
    """Unpulsed matched reference after A through G, retaining the dipole."""
    m = n.pair.t
    tr = [(np.eye(5) + z - 1j * (np.eye(5) - z)) / 2 for z in guide.signs]
    panel, src = m.extension(guide, side)
    w, _, _, cuts = panel
    y = np.zeros((len(w), 5, 2), complex)
    y[src] = x
    field = (cuts**2).sum(1) / 108
    phase = np.exp(-1j * field)
    _, slot = n.chart()
    for turn in range(1, 8):
        assert not y[w[:, 0] != 0].any()
        y *= phase[:, None, None]
        for j in np.flatnonzero(slot[-11:] == turn):
            m.m.gate(j, panel, tr)(y)
    v = y.reshape(-1, 2)
    np.testing.assert_allclose(v.conj().T @ v, np.eye(2), atol=1e-10, rtol=0)

    def gram(z):
        return v.conj().T @ (np.repeat(z, 5)[:, None] * v)

    return gram(field), gram((cuts[:, :-1] - k).sum(1))


def endpoint(side, gap, moment):
    """Isometry in the eigenbasis of the incoming two-line moment form."""
    m, basis = np.linalg.eigh(moment)
    words = [word(side, gap, j, b) for j in range(2) for b in (False, True)]
    readings = np.array([read(*w) for w in words])
    cols = np.zeros((4, 2), dtype=complex)
    for j in range(2):
        lo, hi = readings[2 * j : 2 * j + 2, 0]
        p = (m[j] - lo) / (hi - lo)
        assert 0 <= p <= 1
        cols[2 * j : 2 * j + 2, j] = np.sqrt([1 - p, p])
    return readings, cols @ basis.conj().T


def report(side):
    a, s, (free, s7) = initial(side)
    k = -3 if side == "P" else 0
    readings, v = endpoint(side, 160, s)
    out = v.conj().T @ (readings[:, 1, None] * v)
    difference = out / 108 - np.eye(2) * (446 * k * k / 108) - a
    _, v7 = endpoint(side, 160, s7)
    extra = (
        v7.conj().T @ (readings[:, 1, None] * v7) - 444 * k * k * np.eye(2)
    ) / 108 - free
    facts = n.pair.t.facts
    moved = []
    for j in range(2):
        for high in (False, True):
            x, q = word(side, 160, j, high)
            moved.append(read(x - 90, q))
    return {
        "translated_G_words_S_rungs_gap": moved,
        "compact_floor": lower(side),
        "free_G_minus_444_prefix": facts(free),
        "free_S": facts(s7),
        "extra_over_free_160": facts(extra),
        "extra_extremes_160": np.rint(SCALE * np.linalg.eigvalsh(extra))
        .astype(int)
        .tolist(),
        "least_extra_positive_gap_all_inputs": int(
            np.floor(160 - np.linalg.eigvalsh(extra)[0] * 54)
        )
        + 1,
        "incoming_A_minus_prefix": facts(a),
        "incoming_S": facts(s),
        "G_words_S_rungs_gap": readings.tolist(),
        "paid_at_160": facts(difference),
        "paid_extremes_160": np.rint(np.linalg.eigvalsh(difference) * SCALE)
        .astype(int)
        .tolist(),
        "least_certain_positive_gap_all_inputs": int(
            np.floor(160 - np.linalg.eigvalsh(difference)[0] * 54)
        )
        + 1,
    }


def receipt():
    ids, slot = n.chart()
    assert list(np.flatnonzero(slot == 7)) == [45]
    assert list(np.flatnonzero(slot[445:] == 1)) == [3, 7]
    return {
        "end_holders": [ids[0], ids[-1]],
        "G": ids[45:47],
        "scale": SCALE,
        "N": report("N"),
        "P": report("P"),
        "P_unmatched_S_rungs_gap": read(*word("P", 160, 0, False, True)),
    }


if __name__ == "__main__":
    OUT.write_text(json.dumps(receipt(), indent=2) + "\n")
