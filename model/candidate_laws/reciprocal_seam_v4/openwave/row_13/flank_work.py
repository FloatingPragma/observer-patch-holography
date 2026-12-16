"""Two first free contacts predict the cost of widening both fragment gaps."""

import json
from pathlib import Path

import numpy as np
from scipy.linalg import expm

from ...dynamics import RATE
from . import fragment_work as guide

OUT = Path(__file__).with_suffix(".json")
UNIT = guide.UNIT
staged = guide.original


def probe(before, after):
    """First exterior transfer, with diagonal prices in radians per visit."""
    h = np.diag([before, after]) + RATE * np.array([[1, -1], [-1, 1]])
    stay, crossed = expm(-1j * h)[:, 0]
    return np.array([1.0, abs(crossed) ** 2, abs(stay - crossed) ** 2 / 2])


def run(side, slots):
    t = staged.t
    words, wave, even = staged.free(side, slots)
    g, _ = t.f.panel(side)
    data, _ = t.extension(g, side)
    assert np.array_equal(words, data[0])
    # Block staging changes the electric price only by constants at fixed block totals.
    phase = np.exp(-1j * (data[-1] ** 2).sum(1) / 108)[:, None, None]
    turns = [np.eye(5) * (1 - 1j) / 2 + s * (1 + 1j) / 2 for s in g.signs]
    q = np.asarray(t.m.Q)[words]
    outer = -1 if side == "N" else 2
    flag = (q[:, :4].sum(axis=1) == outer) & (q[:, 9:].sum(axis=1) == outer)
    flag &= ((words[:, :4] != 0).sum(axis=1) == 3) & (words[:, 9:] != 0).all(1)

    # F13, G14, then A1. Leave out unitaries on spectator slots.
    wave *= phase**3
    for link in (1, 10):
        t.m.gate(link, data, turns)(wave)
    # Just the B2 gates needed for the left C3 test. The right eligibility
    # projector commutes with these additional operations.
    wave *= phase
    t.m.gate(0, data, turns)(wave)
    entry = -3 * int(side == "P")
    out = {}
    for name, k, e, step in (("left", 0, entry, 1), ("right", 11, 0, -1)):
        mask = words[:, k] == 1
        rates = probe(e**2 / 108, (e + step) ** 2 / 108)
        out[name] = {
            "start_and_end": [e, e + step],
            "all": [t.facts(p * t.gram(wave[mask])) for p in rates],
            "with_flag": [t.facts(p * t.gram(even @ wave[mask & flag])) for p in rates],
        }
    return out


def report():
    chart, slots = guide.three_returns.chart()
    arms = {}
    for name, starts in (("near", guide.NEAR), ("wide", guide.WIDE)):
        left, _, right = starts
        indices = [left - 1, right + 2]
        assert [slots[i] for i in indices] == [3, 2]
        assert slots[left] == 2 and slots[left + 1] == slots[right + 1] == 1
        arms[name] = [chart["holders"][k + 1 : k + 3] for k in indices]
    return {
        "manifest": chart["manifest"],
        "unit": UNIT,
        "left_right_pairs": arms,
        "rows": ["eligible", "eligible and hop", "eligible and odd"],
        **{side: run(side, slots) for side in "NP"},
    }


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")
