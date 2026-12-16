"""Held BK predictions for two candidate neutral-clock actions at Q."""

import json
from fractions import Fraction as F
from math import exp, sqrt
from pathlib import Path

from ..row_26 import q_release as q

OUT = Path(__file__).with_suffix(".json")
HAND = (1597177765, 1597177773)
SLOPE = F(1, 16)


def sectors(chart, before, source, listener, slope, scalar):
    """Propagate the two signs of S, then ignore the hand at readout."""
    e, z = before
    baseline = q.fb.step(chart, before)[0][listener]
    shifts = []
    cost = F()
    for sign in (1, -1):
        shifted = list(z)
        for edge, orientation in ((source, 1), (source[::-1], -1)):
            f = chart.index[edge]
            flux = -18 * orientation * (scalar - sign) * slope
            shifted[f] += flux / (3 * chart.area[f])
            cost += flux**2 / (2 * 108 * chart.area[f])
        new, _ = q.fb.step(chart, (e, shifted))
        shifts.append(new[listener] - baseline)
    return {
        "shift_by_sign": shifts,
        "mean_change": sum(shifts) / 2,
        "variance_change": ((shifts[0] - shifts[1]) / 2) ** 2,
        "centred_excess": cost,
    }


def report():
    p, home, panel, ids = q.apparatus()
    g = p.chart
    source = HAND[0], home["G"]
    receiver = home["B"], home["K"]
    f = g.index[source[::-1]]
    assert f == g.index[receiver[::-1]] and g.index[source] != g.index[receiver]
    assert g.area[f] == g.area[g.index[source]] == 1
    # The displacement between the two local electric laws is one face
    # direction restricted to the two ends, with sign fixed by X -> G.
    star = [(x, y) for x in HAND for y in g.rows[x] if y > 0]
    controls = {}
    words = {}
    for name, i in zip(q.NAMES, ids, strict=True):
        initial = q.sharp(home, panel, i, False)
        first = q.fb.step(g, (initial, [F()] * len(g.area)))
        mean = first[0][source]
        for edge in star:
            direction = int(g.index[edge[::-1]] == f) - int(g.index[edge] == f)
            assert first[0][edge] == direction * mean
        second = q.fb.step(g, first)
        words[name] = {
            "entry_mean": mean,
            "BK_without_hand": second[0][receiver],
            "fringe_phase_minus_pi_over_two": 2 * SLOPE * mean,
        }
        trial = {
            key: sectors(g, first, source, receiver, slope, scalar)
            for key, slope, scalar in (
                ("factorized", F(), 1),
                ("exchange_only", SLOPE, 0),
                ("full_price", SLOPE, 1),
                ("reverse_full", -SLOPE, 1),
            )
        }
        assert not controls or trial == controls
        controls = trial
    return {
        "manifest": p.faces["runs"]["level202-r3000"],
        "source": source,
        "receiver": receiver,
        "hand": HAND,
        "slope": SLOPE,
        "words": words,
        "held_changes_all_words": controls,
    }


def cost_floor(separation=F(4, 9)):
    """Lower coefficient on squared signed-fringe change across two inputs."""
    d2 = float(separation**2)
    return 3 * exp(-d2 / 24) / (4 * d2)


def visibility(slope):
    """Chart-independent c5 interval with the two incident unit faces."""
    return exp(-2 * slope**2 * 9 * sqrt(3)), exp(-2 * slope**2 * 6)


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), default=str, indent=2) + "\n")
