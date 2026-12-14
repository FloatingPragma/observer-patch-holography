"""A charged colour-vacancy word and two independent local action readings."""

import json
from math import cos, hypot, log, pi, sqrt
from pathlib import Path

import numpy as np

from . import shared_relays as relays

OUT = Path(__file__).with_suffix(".json")
UNIT = 10**12
G = pi / 4


def pack(a):
    return np.rint(np.asarray(a) * UNIT).astype(int).tolist()


def panel(first, field):
    """First is the owner of the higher-electric-cost colour at launch."""
    banks = []
    for k in (1, 2, 3):
        s = relays.Sector([(first, 483)], {first: k, 483: 0}, [field])
        assert s.fluxes == ((field,), (field - 1,))
        banks.append(s)
    return banks


def compare(first, field):
    banks = panel(first, field)
    a, b = banks[0].electric
    mu = G + (a + b) / 2
    d = (a - b) / 2
    w = hypot(G, d)
    p, q = [abs(banks[0].evolve(t)[1]) ** 2 for t in (1, 2)]
    c = q / (2 * p) - 1
    assert -1 < c < 0 and abs(c - cos(2 * w)) < 1e-13
    lottery = np.array([1, -2 * c, 1]) / (2 - 2 * c)
    records = {}
    for name, phase in (("plus", 1), ("minus", -1), ("quadrature", 1j)):
        v = np.array([sqrt(3), phase]) / 2
        # Read x at the first owner, then locate x after the visit.
        time = np.zeros((4, 2))
        # Read both endpoints once, without any earlier intervention.
        joint = np.zeros((3, 3, 2))
        for k, s in enumerate(banks):
            for t in range(3):
                joint[t, k] = abs(s.evolve(t, v)) ** 2 / 3
            for i, x in enumerate((k + 1, 0)):
                marked = np.eye(2)[i]
                time[x] += (
                    abs(v[i]) ** 2 * abs(s.evolve(1, marked)[[i, 1 - i]]) ** 2 / 3
                )
        raw = joint[:, :, 0].sum(axis=1)
        price = mu + (lottery @ raw - 0.5) * (2 * w * w / d)
        odd = abs(v[0] - v[1]) ** 2 / 2
        direct = a * abs(v[0]) ** 2 + b * abs(v[1]) ** 2 + 2 * G * odd
        assert abs(price - direct) < 1e-12
        records[name] = dict(
            temporal=pack(time),
            spatial=pack(joint),
            odd=pack(odd),
            colour_hits=pack(raw),
            action=pack(direct),
            from_hits=pack(price),
        )
    return dict(
        oriented_link=[first, 483],
        fields=[field, field - 1],
        transfers=pack([p, q]),
        log_eight_deficit=pack(log(2) + p * log(p) + (1 - p) * log(1 - p)),
        probabilities=pack(lottery),
        response_per_radian=pack(log(3) * d / (2 * w * w)),
        error_multiplier=pack(2 * w * w / d),
        records=records,
    )


def read():
    chart = relays.preparation(4)
    assert chart["holders"][2:] == [481, 483, 480]
    assert chart["field"][-2:] == [4, -1] and all(chart["bridges"])
    return dict(
        chart=chart,
        unit=UNIT,
        held_transfer=[483, 482, 6, 5],
        temporal_order=["first", "second"],
        spatial_order=["CV", "VC"],
        equal_colour_per_radian=pack(log(2) / (8 * G)),
        separate_releases=[compare(481, 4), compare(480, 1)],
        proper_area=None,
        gravitational_coupling=None,
    )


if __name__ == "__main__":
    print(json.dumps(read(), indent=2, allow_nan=False))
