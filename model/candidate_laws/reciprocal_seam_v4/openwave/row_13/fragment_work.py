"""Compare opening three groups before and after a freely changing contact schedule."""

import json
from math import cos, sin
from pathlib import Path

import numpy as np

from . import dipole_split as original
from . import three_returns

OUT = Path(__file__).with_suffix(".json")
NEAR = (392, 402, 410)
WIDE = (374, 402, 428)
WIDTH = (4, 5, 3)
UNIT = original.t.UNIT


def cone(slots, starts):
    """Relative contacts that can see a stock and the resulting absolute windows."""
    windows = [(a, a + w - 1) for a, w in zip(starts, WIDTH, strict=True)]
    for count in range(9):
        step = 1 + count % 7
        links = [
            [k - a for k in range(lo - 1, hi + 1) if slots[k] == step]
            for a, (lo, hi) in zip(starts, windows, strict=True)
        ]
        windows = [
            (lo - int(slots[lo - 1] == step), hi + int(slots[hi] == step))
            for lo, hi in windows
        ]
        yield links, windows


def launch(side, slots):
    """E12 through G14 gives only electric phases on this support."""
    assert max(slots[443:]) <= 4
    words, v, even = original.free(side, slots)
    q = np.asarray(original.t.m.Q)[words]
    outer = -1 if side == "N" else 2
    flag = (q[:, :4].sum(1) == outer) & (q[:, 9:].sum(1) == outer)
    flag &= ((words[:, :4] != 0).sum(1) == 3) & (words[:, 9:] != 0).all(1)

    def rates(mask):
        return original.t.facts(original.t.gram(even @ v[mask]))

    entering = -3 * int(side == "P")
    cuts = (entering, entering + outer, -outer, 0)
    work = sum(
        (b - a) * (cuts[i] ** 2 - cuts[i + 1] ** 2)
        for i, (a, b) in enumerate(zip(NEAR, WIDE, strict=True))
    )
    return {
        "flag": rates(flag),
        "flag_and_444_vacant": rates(flag & (words[:, 0] == 0)),
        "cuts": cuts,
        "opening_rungs": work,
        "phase_XY": {
            str(j): [round(fn(-j * work / 108) * UNIT) for fn in (cos, sin)]
            for j in (6, 7)
        },
    }


def report():
    data, slots = three_returns.chart()
    a, b = [list(cone(slots, starts)) for starts in (NEAR, WIDE)]
    assert all(a[j][0] == b[j][0] for j in range(8))
    assert a[8][0] != b[8][0]
    return {
        "manifest": data["manifest"],
        "unit": UNIT,
        "holders": {
            str(x): data["holders"][x + 1]
            for x in sorted({*NEAR, *WIDE, 380, 398, 444, 448, 452})
        },
        "contacts_relative_to_each_start": [links for links, _ in a[:8]],
        "near_at_8": a[7][1],
        "wide_at_8": b[7][1],
        "near_at_9": a[8][1],
        "wide_at_9": b[8][1],
        **{side: launch(side, slots) for side in "NP"},
    }


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")
