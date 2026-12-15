"""One routed colour sign and separate active prices on six singlet holders."""

import json
from math import atan
from pathlib import Path

import numpy as np

from . import six_radii as guide

OUT = Path(__file__).with_suffix(".json")
UNIT = 10**12
DIAL = 2 * atan(1 / 8)
WORDS = np.indices((3,) * 6).reshape(6, -1)
# Signed exposures of q_2. Reflect each row to obtain q_3.
WEIGHTS = {
    "A": ((1, -1), (0, 1, -1), (0, 1), (0, 0, 2)),
    "B": ((-1, 1, 0), (1, 0), (2, 0, 0)),
}


def source():
    def det(x, y, z):
        return (y - x) * (z - x) * (z - y) // 2

    return det(*WORDS[::2]) * det(*WORDS[1::2]) / 6


def swap(x, j):
    return x[guide.SWAP[j]]


def turn(x, j):
    return (x + 1j * swap(x, j)) / (1 + 1j)


def odd(x, j):
    return np.linalg.norm(x - swap(x, j)) ** 2 / 4


def settings():
    ref = source()
    for name, t in [("minus", -DIAL), ("reference", 0), ("plus", DIAL)]:
        yield name, ref + (np.exp(-1j * t) - 1) * (ref - swap(ref, 1)) / 2
    yield "swapped", swap(ref, 1)


def sign_rates(x, site, origin):
    # Route one end next to the other, turn once, then undo the routing.
    j = site - 1
    active = site if site % 2 == (origin == "A") else j
    y = swap(x, j)
    routed = swap(turn(y, site), j)
    return [odd(x, active), odd(routed, active), 1 - odd(y, site)]


def visits(x, origin):
    out = []
    for weights in WEIGHTS[origin]:
        edges = range(len(weights) == 2, 5, 2)
        out.append([np.linalg.norm(x[WORDS[j] == WORDS[j + 1]]) ** 2 for j in edges])
        for j in edges:
            x = turn(x, j)
    return out


def price(row, site, origin):
    total = 0
    for w, seen in zip(WEIGHTS[origin], row["equal"], strict=True):
        coeff = w if site == 2 else w[::-1]
        total += np.dot(coeff, 1 - 2 * np.array(seen) / UNIT)
    return total


def panel(x, origin):
    def pack(v):
        return np.rint(UNIT * np.asarray(v)).astype(int).tolist()

    return dict(
        signs=[pack(sign_rates(x, j, origin)) for j in (2, 3)],
        equal=[pack(r) for r in visits(x, origin)],
    )


def report():
    return dict(
        chart=guide.chart(),
        unit=UNIT,
        dial=DIAL,
        columns=["plain_odd", "routed_odd", "outer_even"],
        arms={
            name: {origin: panel(x, origin) for origin in WEIGHTS}
            for name, x in settings()
        },
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")
