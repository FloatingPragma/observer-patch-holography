"""Compare the two Q-release receivers through their common neighbour."""

import json
from fractions import Fraction as F
from itertools import pairwise
from pathlib import Path

from ..row_26 import q_release as q

OUT = Path(__file__).with_suffix(".json")
Q, B, M = 12, 1, 3
MAIN = (Q, M, B)
HELD = (Q, 14, 6, B)
BRIDGE = (1597177737, 1597177414)


def neighbours(g, i):
    return {g.index[d[::-1]] for d in g.boundary[i]}


def marked(g, first, turns):
    e, z = first
    pilot = e.copy()
    for j, amplitude in turns.items():
        for d in g.boundary[j]:
            q.fb.add(pilot, d, amplitude)
    assert all(d in g.index for d, v in pilot.items() if v)
    return q.fb.step(g, (pilot, z))[0]


def ratio(v, path):
    """Recover K_start / K_end with v[receiver, sender]."""
    k = F(1)
    for a, b in pairwise(path):
        k *= v[b, a] / v[a, b]
    return k


def design(g):
    # Use the same blind neighbour for both reverse reads at M.
    keys = {(i, j) for i in (Q, B) for j in neighbours(g, i)}
    for path in (MAIN, HELD):
        for i, j in pairwise(path):
            keys.update(((i, j), (j, i)))
    for i, j in sorted(keys):
        safe = [
            d for d in g.boundary[i] if g.index[d[::-1]] not in {j, *neighbours(g, j)}
        ]
        read = BRIDGE if i == M else safe[0]
        assert read in safe
        # Double the B→M drive to balance the Q→M drive.
        yield i, j, read, 2 if (i, j) == (M, B) else 1


def report():
    p, h, panel, ids = q.apparatus()
    g = p.chart
    assert g.index[tuple(p.reg["panels"]["Q"]["tap"])[::-1]] == Q
    assert g.index[h["K"], h["B"]] == B
    assert neighbours(g, Q) & neighbours(g, B) == {M}
    assert Q not in neighbours(g, B)
    rows = list(design(g))
    results = {}
    for word, idx in zip(q.NAMES, ids, strict=True):
        initial = q.sharp(h, panel, idx, False)
        first = q.fb.step(g, (initial, [F()] * len(g.area)))
        blank = marked(g, first, {})
        v = {}
        for i, j, read, amp in rows:
            hi, lo = (marked(g, first, {j: sign * amp})[read] for sign in (1, -1))
            assert hi + lo == 2 * blank[read]
            v[i, j] = (hi - lo) / (2 * amp)
        results[word] = {
            "gains": list(v.values()),
            "bridge_blank_Q_minus2B_both": [
                marked(g, first, turns)[BRIDGE]
                for turns in ({}, {Q: 1}, {B: -2}, {Q: 1, B: -2})
            ],
            "K_Q_over_K_B": [ratio(v, path) for path in (MAIN, HELD)],
        }
    return {
        "manifest": p.faces["runs"]["level202-r3000"],
        "paths": [MAIN, HELD],
        "receiver_sender_read_amplitude": rows,
        "outcomes": results,
    }


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2, default=str) + "\n")
