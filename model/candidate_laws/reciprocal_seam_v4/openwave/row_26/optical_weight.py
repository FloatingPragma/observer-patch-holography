"""Resolve two face weights by timing a cancelled and a delayed electric reply."""

import json
from collections import defaultdict
from fractions import Fraction as F
from pathlib import Path

from . import balanced_signal as bs

OUT = Path(__file__).with_suffix(".json")
wave = bs.pw.iw.wave
# The first two legs meet BK at K. The last three see no first increment.
TAPS = {
    "L": (7787, 7785),
    "R": (7786, 7787),
    "BK": (7784, 7787),
    "G": (7766, 7767),
    "D4": (7776, 7732),
    "D5": (7783, 7782),
    "D8": (7772, 7775),
}


def apparent(rates, scale):
    """At an integral handoff, recover E from one-visit hop and odd rates."""
    p, o = rates
    return round(0.5 - (0.5 - o) / (p * scale))


def active(n):
    p, labels, e, pairs, bk = bs.prepare(n - 1, -3 * n)
    labels[bk[0]] = 2
    g = p.chart
    original = labels.copy()
    z = [F()] * len(g.area)
    costs, jumps = bs.launch(p, labels, e, z, pairs)
    assert list(jumps.values()) == [4, -4, 4]
    curls, detectors, fields = [], [], []
    for i in range(4):
        fields.append(int(e[bk]))
        # All material questions terminate their own copies.
        detectors.append(bs.pw.iw.meter(p, bk, labels, e)[:2])
        if i < 3:
            curls.append(
                [sum(e[d] for d in g.boundary[g.index[f]]) for f in (bk, bk[::-1])]
            )
            e, z = bs.fr.balance.step(g, (e, z))
    pay, back = bs.launch(p, labels, e, z, pairs)
    assert costs + pay == ["0"] * 6 and labels == original
    assert all(back[d] == -j for d, j in jumps.items())
    angle, chi = bs.calibration()
    decoded = [apparent(r, chi / angle) for r in detectors]
    assert decoded == fields
    x, y, v = (a - b for a, b in curls)
    assert not x and curls[0][0] and decoded[0] == decoded[1]
    a = (decoded[1] - decoded[2]) / y if y else None
    held = 2 * decoded[2] - decoded[1] - a * v if a is not None else None
    return {
        "n": n,
        "curls": [list(map(str, c)) for c in curls],
        "hop_minus": detectors,
        "decoded": decoded,
        "common": None if a is None else str(a),
        "predict_last": None if held is None else str(held),
    }


def contrast(g, jumps, skew=F()):
    """The nonzero skew control changes just the two BK coefficients."""
    e = defaultdict(F)
    for d, j in jumps.items():
        bs.fr.outside.add(e, d, j)
    weights = [F(1, 9 * x) for x in g.area]
    bk = wave.link(*TAPS["BK"])
    weights[g.index[bk]] *= 1 + skew
    weights[g.index[bk[::-1]]] *= 1 - skew
    out = {k: [] for k in TAPS}
    z = [F()] * len(weights)
    for n in range(3):
        z = [
            z[i] - weights[i] * sum(e[d] for d in bd) for i, bd in enumerate(g.boundary)
        ]
        for i, bd in enumerate(g.boundary):
            if z[i]:
                # The pulse cannot need an omitted neighbour through write 3.
                assert n == 2 or all(d[::-1] in g.index for d in bd)
                for d in bd:
                    bs.fr.outside.add(e, d, z[i])
        for k, d in TAPS.items():
            edge = wave.link(*d)
            out[k].append(z[g.index[edge]] - z[g.index[edge[::-1]]])
    return out


def ratio(readings):
    left, r, b = (readings[k][1] / readings[k][0] for k in ("L", "R", "BK"))
    return (b - left) / (r - b)


def infer(readings):
    """Local temporal ratios and exact silence. Reserve BK for a check."""
    if any(any(readings[k][:2]) for k in ("D4", "D5", "D8")):
        raise ValueError("early exterior signal")
    left, r, g = (readings[k][1] / readings[k][0] for k in ("L", "R", "G"))
    other = (r - left) / 3
    common = g - left - other
    return common, other, left + 8 * common + 2 * other - 1, (left + r) / 2


def report():
    p, labels, e, pairs, _ = bs.prepare(0, -3)
    _, jumps = bs.launch(p, labels, e, [F()] * len(p.chart.area), pairs)
    rows = contrast(p.chart, jumps)
    skewed = contrast(p.chart, jumps, F(1, 10))
    return {
        "manifest": p.faces["runs"]["level202-r3000"],
        "active": [active(n) for n in (1, -1, 0)],
        "taps": {k: list(v) for k, v in TAPS.items()},
        "increments": {k: list(map(str, v)) for k, v in rows.items()},
        "right_over_left": str(ratio(rows)),
        "common_other_retention_held_BK": list(map(str, infer(rows))),
        "skew_ratio": str(ratio(skewed)),
        "skew_D5": list(map(str, skewed["D5"][:2])),
    }


if __name__ == "__main__":
    print(json.dumps(report(), indent=2))
