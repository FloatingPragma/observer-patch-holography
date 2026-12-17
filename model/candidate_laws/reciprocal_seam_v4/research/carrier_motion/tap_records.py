"""Stopped releases observed at two single electric contacts, Level 2.

The route is retained here for independent checks only. The deposited
record has the starting address, relative stops, projected binary cuts,
rounded electric responses and a separate exact arithmetic check.
"""

import json
from itertools import pairwise

import numpy as np

from ....reciprocal_seam.electric import swap_term
from . import tap_address as address

SCALE = 10000
SAMPLES = 66
LATE = 137
SHORT = (0, 16, 32, 35, 35, 34, 46, 41)
SPINE = (0, 64, 48, 51, 49, 60, 54, 55, 52, 132, 296, 299, 297, 146, 158, 153)
TAIL = (290, 291, 288, 152)
ROUTES = (
    SHORT,
    *(SPINE + TAIL[:i] + ((SPINE + TAIL[:i])[-1],) * (4 - i) for i in range(5)),
)
KEYS = ("larch", "elm", "pine", "ash", "yew", "oak")


class Field:
    """Scaled integer update of E and three times the face flux."""

    def __init__(self, c, corners):
        self.e, self.f = np.nonzero(c)
        self.sign = c[self.e, self.f].astype(object)
        self.counts = c.shape
        self.base = address.denominator(corners)
        self.rate = np.array([self.base * 2 // (3 * k) for k in corners], dtype=object)

    def zero(self):
        a, b = self.counts
        return np.zeros(a, dtype=object), np.zeros(b, dtype=object), 1

    def step(self, old, move=None):
        e, r, b = old
        if move is not None:
            e = e.copy()
            e[move[0]] += b * move[1]
        x = r.copy()
        np.add.at(x, self.f, -self.sign * e[self.e])
        y = e * self.base
        np.add.at(y, self.e, self.sign * (self.rate * x)[self.f])
        return y, self.base * x, b * self.base


def transfer(links, a, b):
    if a == b:
        return None
    k = links.index(tuple(sorted((a, b))))
    left, right = (1, 0) if a < b else (0, 1)
    op = swap_term(left, right, 0)
    assert (op.left, op.right, op.amplitude) == (right, left, 1)
    return k, op.flux


def cut_bank(classes):
    return [
        {a for group in classes for j, a in enumerate(group) if (j >> bit) & 1}
        for bit in range(3)
    ]


def cuts(bank, links, system):
    # The initial launch at 0 is outside all three sets. Subtract the
    # parked comparison. Sum incoming shifts, positive outward divergence.
    e, _, den = system
    y = []
    for subset in bank:
        assert 0 not in subset
        total = sum(
            k * ((a in subset) - (b in subset))
            for k, (a, b) in zip(e, links, strict=True)
        )
        assert total in (0, den)
        y.append(int(total == den))
    return y


def record(route, setup, cert):
    links, bank, field = setup
    sensors = [links.index(a) for a in address.TAPS[2]]
    steps = [field.zero()]
    for a, b in pairwise(route):
        assert {a, b}.isdisjoint({12, 18, 19})
        steps.append(field.step(steps[-1], transfer(links, a, b)))
    panels = [{"tap": t, "scores": []} for t in sensors]
    bits = []
    # Extend copies of each stopped prefix. No detector acts en route.
    for i, v in enumerate(steps):
        bits.append(cuts(bank, links, v))
        final = i == len(steps) - 1
        for panel in panels:
            panel["scores"].append([])
            if final:
                panel["exact_residues"] = []
        for j in range(1 + 2 * cert["independent_faces"] if final else SAMPLES):
            if j:
                v = field.step(v)
            e, _, den = v
            inv = pow(den, -1, cert["modulus"]) if final else 0
            for panel in panels:
                num = e[panel["tap"]]
                if j < SAMPLES:
                    panel["scores"][-1].append((2 * num * SCALE + den) // (2 * den))
                if final:
                    panel["exact_residues"].append(num * inv % cert["modulus"])
                    if j == LATE:
                        panel["held"] = (2 * num * SCALE + den) // (2 * den)
    return {"release": route[0], "shared_bits": bits, "receivers": panels}


def make():
    cert = json.loads(address.SAVE.read_bytes())["levels"][1]
    row, links, _, c, classes = address.component(2)
    field = Field(c, row["corners"])
    sets = cut_bank(classes)
    assert field.base == cert["step_denominator"]
    # All continuations after reaching 153 have identical readings on
    # both non-bridge taps. Compute the four extra tails directly too.
    run = {
        k: record(route, (links, sets, field), cert)
        for k, route in zip(KEYS, ROUTES, strict=True)
    }
    return {
        "source": {k: cert[k] for k in ("level", "manifest_sha256", "archive_sha256")},
        "scope": "Calculated electric means against the parked charge. Each stopped prefix includes 66 local readings beginning at that stop. Residues of the exact rational means on the final cut are a separate arithmetic test. Each sharp shared bit is a cut reading against the parked control.",
        "scale": SCALE,
        "later_wait": LATE,
        "cut_sets": [sorted(s) for s in sets],
        "trials": dict(sorted(run.items())),
    }


if __name__ == "__main__":
    print(json.dumps(make(), separators=(",", ":"), allow_nan=False))
