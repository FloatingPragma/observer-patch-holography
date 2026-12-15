"""Paired electric readings after the same single-gap release. Integer rungs."""

from functools import lru_cache
import json
from pathlib import Path

from . import single_extension as flight

OUT = Path(__file__).with_suffix(".json")
LEFT, RIGHT = 47, 455
CENTRE_SUM = LEFT + RIGHT
WORD = (1, 0, 1, 1, -3, 1, 1, 0, 1)


def compare(x, q, end=RIGHT):
    def rungs(places, order):
        s = 0
        cost = 0
        charges = dict(zip(places, order, strict=True))
        total = sum(order)
        for i in range(455):
            s += charges.get(i, 0)
            cost += (s - total) ** 2
        return cost

    assert LEFT <= min(x) and max(x) <= end <= RIGHT
    return [rungs(x, q), rungs([LEFT + end - i for i in x], q)]


@lru_cache(None)
def best(width, positive, lower, s, meter, maximize):
    """Optimize a sum over internal cuts with the two endpoint fields fixed."""
    if width == 1:
        return 0
    values = []
    for a, b, step in ((0, 0, 0), (1, 0, 1), (0, 1, -3)):
        p = positive - a
        l_count = lower - b
        if min(p, l_count) < 0 or p + l_count >= width:
            continue
        t = s + step
        cost = t * (t - 3) if meter == "relative" else t * t
        values.append(cost + best(width - 1, p, l_count, t, meter, maximize))
    return (max if maximize else min)(values)


def wide_caps(panel, s, meter):
    a, b = panel["left"]
    c, d = panel["right"]
    # Mirror price = 47*9 + sum(s^2) over forward cuts of the panel.
    rest = (
        (c - b) * s * (s - 3)
        if meter == "relative"
        else (c - b) * s**2 + (LEFT + RIGHT - d) * 9
    )
    values = []
    for low in (0, 1):
        n = s + 3 * low
        values.append(
            rest
            + best(b - a + 1, n, low, 0, meter, True)
            + best(d - c + 1, 6 - n, 1 - low, s, meter, True)
        )
    return values


def report():
    prior = flight.report()
    a, b = prior["compact"]
    sides = [prior["N_and_P_prefix_1"], prior["P_prefix_2"]]
    controls = []
    for gaps in (
        [0] * 8,
        [29, 29, 29, 0, 0, 29, 29, 28],
        [87, 0, 0, 0, 0, 0, 0, 86],
    ):
        x = [161]
        for g in gaps:
            x.append(x[-1] + 1 + g)
        controls.append(dict(places=x, readings=compare(x, WORD)))
    holders, _ = flight.d.launch.n.chart()
    return dict(
        manifest=prior["manifest"],
        panel_holders=[holders[LEFT], holders[RIGHT]],
        stop=prior["free_stop"],
        controls=controls,
        P_reversed_compact_min=(CENTRE_SUM - b) * 9
        + best(b - a + 1, 6, 1, 0, "reverse", False),
        P_relative_compact_min=best(b - a + 1, 6, 1, 0, "relative", False),
        P_reversed_wide_max=[
            wide_caps(v, s, "reverse") for s, v in enumerate(sides, 1)
        ],
        P_relative_wide_max=[
            wide_caps(v, s, "relative") for s, v in enumerate(sides, 1)
        ],
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")
