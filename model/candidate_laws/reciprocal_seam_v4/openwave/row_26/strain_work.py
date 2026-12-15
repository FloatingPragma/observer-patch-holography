"""Read a contact-spacing variation with a supplied two-colour receiver."""

from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from . import strain_overlap as relay

OUT = Path(__file__).with_suffix(".json")
UNIT = 25 * 16 * relay.UNIT
# (active edge at 290, idle edge, active edge on the other side of the idle edge)
ORIGINS = ((1, 2, 3), (2, 1, 0))
W = relay.wall


def shift(z, origin, reverse, s):
    """Move s from the active edge to the idle one. None means whole swaps."""
    a, b, c = origin
    steps = [(a, None if s is None else 1 - s), (b, s), (c, 1)]
    for j, x in steps[::-1] if reverse else steps:
        swapped = z[W.s.SWAP[j]]
        z = swapped if x is None else (z + 1j * x * swapped) / (1 + 1j * x)
    return W.turn(z, (4,)) if a == 2 else z


def match(y, z, phase):
    """Receiver labels 12 and 21 select the two branches. Count every match."""
    # Each row holds the two coefficients for one equal answer in one basis.
    bases = np.stack(list(relay.one_visit.bases()))
    amplitudes = (bases[:, 0] * bases[:, 1]).conj()
    prob = np.sum(abs(y + phase * z) ** 2) * np.sum(abs(amplitudes) ** 2) / 8
    k = int(round(prob * UNIT))
    assert abs(prob - k / UNIT) < 1e-12
    return k


def settings(z, origin, reverse):
    base = shift(z, origin, reverse, 0)
    readings = []
    for s in (1, None, 0.5):
        y = shift(z, origin, reverse, s)
        readings.append([match(base, y, phase) for phase in (1, 1j)])
    return readings


def infer(readings):
    """Normalized receiver loss slope and independent half-displacement prediction."""
    (x, y), (u, v) = 4 * np.array(readings[:2]) / UNIT - 1
    slope = y + (1 - u - v) / 2
    hold = ((1 + 1j) * (1 + x - 1j * y) / 2 - (u - 1j * v) / 4) / (0.75 + 1j)
    return slope, np.array([1 + hold.real, 1 - hold.imag]) / 4


def report():
    receipt = relay.OUT.read_bytes()
    return dict(
        chart=json.loads(receipt)["chart"],
        source_sha256=sha256(receipt).hexdigest(),
        unit=UNIT,
        fields="Match numerators by origin A,B then order abc,cba then displacement 1, whole swaps on a and b, supplied 1/2. Columns are receiver phases 1,i.",
        trials={
            label: [
                [settings(z, origin, order) for order in (False, True)]
                for origin in ORIGINS
            ]
            for label, z in relay.launches()
        },
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")
