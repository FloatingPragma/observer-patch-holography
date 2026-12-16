"""A first intergroup contact and the two switches immediately following it."""

import json
from pathlib import Path

import numpy as np

from . import flank_work as f

OUT = Path(__file__).with_suffix(".json")
UNIT = f.UNIT


def hop(rungs):
    return f.probe(0, rungs / 108)[1]


def launch(side, slots):
    """Backward cone of the eligibility and incoming tip sign on the original pair."""
    t = f.staged.t
    w, v, _ = f.staged.free(side, slots)
    guide, _ = t.f.panel(side)
    data, _ = t.extension(guide, side)
    np.testing.assert_array_equal(w, data[0])
    turns = [np.eye(5) * (1 - 1j) / 2 + s * (1 + 1j) / 2 for s in guide.signs]
    phase = np.exp(-1j * (data[-1] ** 2).sum(1) / 108)[:, None, None]
    # F13 through A1, B2, then C3 through A8. No order or sign read.
    for length, links in ((3, (1, 6)), (1, (2, 5, 7)), (6, (6,))):
        v *= phase**length
        for k in links:
            t.m.gate(k, data, turns)(v)

    q = np.asarray(t.m.Q)[w]
    e = 1 if side == "N" else -2
    hit = (q[:, :4].sum(1) == -e) & (q[:, 9:].sum(1) == -e)
    hit &= ((w[:, :4] != 0).sum(1) == 3) & (w[:, 9:] != 0).all(1)
    # Middle positive at 406 just before C3, right at 410 before B2.
    # The retained 405 must be vacant just after A8.
    hit &= (w[:, 8] == 1) & (w[:, 9] == 1) & (w[:, 7] == 0)
    # Left guard fails only on two consecutive successful outward hops.
    empty = np.array(
        [
            1 - hop(j * (j + 2)) ** 2 if label else 1
            for label, j in zip(w[hit, 3], q[hit, 3], strict=True)
        ]
    )
    a, b = 1 - 2 * e, 1 + 2 * e
    x, y = hop(a), hop(b)
    incoming = v[hit] * np.sqrt(empty * x * y**2)[:, None, None]
    even = (incoming + guide.signs[3] @ incoming) / 2
    return {
        "pass": t.facts(t.gram(incoming)),
        "pass_and_even": t.facts(t.gram(even)),
        "wide_tip_hops": [x, y],
        "excess_C10": (a * x + b * y) / 108 + f.RATE * (y - x),
        "excess_D11": (a * x * (1 + x) + b * y * (1 + y)) / 108 + f.RATE * y**2,
    }


def report():
    chart, slots = f.guide.three_returns.chart()
    return {
        "manifest": chart["manifest"],
        "unit_for_rates": UNIT,
        "holders": {
            str(j): chart["holders"][j + 1]
            for j in (379, 380, 397, 405, 406, 407, 408, 423, 424, 425, 426)
        },
        **{side: launch(side, slots) for side in "NP"},
    }


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")
