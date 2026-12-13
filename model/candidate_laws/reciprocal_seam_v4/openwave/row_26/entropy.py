"""Two-copy entropy comparison on each independently released screening contact."""

import argparse
from hashlib import sha256
import json
from math import acos, atanh, sqrt
from pathlib import Path

import numpy as np

from ... import dynamics
from ..row_19 import shared
from ..row_27 import neighbour_phase
from . import screening

OUT = Path(__file__).with_suffix(".json")
UNIT = 10**12


def fit(p1, p2):
    c = p2 / (2 * p1) - 1
    z2 = 1 - 2 * p1 / (1 - c)
    if not -1 < c <= 0 or not 0 < z2 < 1:
        raise ValueError("unresolved tilt or no positive short wait mixture")
    w = acos(c) / 2
    z = sqrt(z2)
    return np.array([1, -2 * c, 1]) / (2 - 2 * c), z, atanh(z) / w


def bank(edge, weights, high=False):
    a, b = edge
    g = dynamics.Sector([edge], {a: 1 - int(high), b: int(high)}, [-int(high)])
    columns = np.eye(2)
    first = g.evolve(1)
    out = []
    for mark in (False, True):
        preparations = (
            zip(abs(first) ** 2, columns, strict=True) if mark else [(1.0, first)]
        )
        ensemble = [
            (p * q, g.evolve(n, v))
            for p, v in preparations
            for n, q in enumerate(weights)
        ]
        out.append(ensemble)
    return out


def odd(left, right):
    """Project onto odd whole-copy exchange on each trial, including the link."""
    return sum(
        p * q * np.linalg.norm(np.kron(x, y) - np.kron(y, x)) ** 2 / 4
        for p, x in left
        for q, y in right
    )


def summarize(edge, weights):
    low, marked = bank(edge, weights)
    # The high arm enumerates its two words in the reverse order.
    high, _ = bank(edge, weights, True)
    high = [(p, v[::-1]) for p, v in high]
    fair = [(p / 2, v) for p, v in low + high]
    return {
        key: [round(UNIT * odd(reference, trial)) for trial in [low, marked, high]]
        for key, reference in [("low", low), ("high", high), ("fair", fair)]
    }


def junction():
    guide = neighbour_phase.arm(False, True)
    i = guide.words.index((0, 1, 4, 0))
    j = guide.words.index((4, 1, 0, 0))
    assert guide.fluxes[i] == guide.fluxes[j] == (0, 0, 0)
    # Price difference of plus and minus superpositions at one fixed stop.
    return [
        round(UNIT * 2 * guide._generator(layer)[i, j]) for layer in guide.layers[:2]
    ]


def read():
    calibrated = screening.OUT.read_bytes()
    sample = json.loads(calibrated)
    marks = shared.OUT.read_bytes()
    receipt = json.loads(marks)
    assert sha256(calibrated).hexdigest() == receipt["screening_sha256"]
    assert (
        sample["contacts"] == receipt["contacts"] == screening.placement()["contacts"]
    )
    assert sample["unit"] == receipt["unit"] == UNIT
    p1, p2 = [r[0] / UNIT for r in sample["each"]["low"][1:]]
    weights, z, beta = fit(p1, p2)
    trials = [summarize(edge, weights) for edge in sample["contacts"]]
    assert len(trials) == 6 and all(row == trials[0] for row in trials)
    contrast = trials[0]["low"][1] - trials[0]["low"][0]
    # Independent generator price from the first recorded electric and odd rates.
    mark = receipt["each"]["low"]
    dq, de, do = (np.array(mark["marked"][0]) - mark["free"][0]) / UNIT
    assert dq == de == 0
    price = 2 * dynamics.RATE * do
    return dict(
        acquisition=sample["acquisition"],
        shared_sha256=sha256(marks).hexdigest(),
        contacts=sample["contacts"],
        unit=UNIT,
        waits=[round(x * UNIT) for x in weights],
        columns=["low", "low_marked_at_one", "high"],
        odd_copy_rates=trials[0],
        mark_work=round(price * UNIT),
        entropy_slope_from_odd=round(4 * atanh(z) * contrast / z),
        entropy_slope_from_work=round(beta * price * UNIT),
        junction_plus_minus=junction(),
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    result = read()
    if args.write:
        OUT.write_text(json.dumps(result, indent=2) + "\n")
    assert result == json.loads(OUT.read_bytes())
    print(
        result["odd_copy_rates"],
        result["entropy_slope_from_odd"],
        result["entropy_slope_from_work"],
    )
