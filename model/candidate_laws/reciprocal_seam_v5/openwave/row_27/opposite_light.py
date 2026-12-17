"""Opposite flight and bearing forecasts from the signed fork-204 source banks."""

import json
from fractions import Fraction
from hashlib import sha256
from math import pi
from pathlib import Path

import numpy as np

from ...research.holography.common.settled.raytensor import panel, uniform
from ...research.holography.common.settled.raytensor.matter import equal

OUT = Path(__file__).with_suffix(".json")
RADIUS = 3 / 4
COEFFICIENT = 4 / (3 * pi) * float(equal.D**2) / (36 * 21)


def contrast(row, shared):
    """Use every paired offer. Keep H's original journal and gain convention."""
    joint = np.array(row["joint"])
    assert joint.shape == (6, 6, 7) and joint.min() >= 0 and joint.sum() == equal.N
    a, b, _, c, d, _, _ = joint.sum(axis=(0, 1))
    signed = (int(a + c) - int(b + d)) / equal.N
    k = Fraction(row["keep"])
    gain = Fraction(row["native_gain"])
    assert gain * k == equal.D
    # Bernstein bounds on the signed ternary difference, as in EQUAL.
    assert Fraction(row["normal"][0]) == Fraction(5, 4)
    assert sum(Fraction(v) ** 2 for v in row["normal"][1:]) == Fraction(9, 16)
    variance = float(min(1, 2 * gain) ** 2 * (k if shared else k**2))
    scale = 108 / float(equal.D**2)
    return scale * signed, scale * equal.width(variance, 2)


def forecast(rows, shared=False):
    result = []
    for j in range(3):
        terms = []
        for s in (1, -1):
            row = rows[2 * j + 1 + int(s < 0)]
            target = [Fraction(5, 4), 0, 0, 0]
            target[j + 1] = Fraction(3 * s, 4)
            assert list(map(Fraction, row["normal"])) == target
            terms.append(contrast(row, shared))
        (a, x), (b, y) = terms
        result.append([(a - b) * 4 / 15, (x + y) * 4 / 15])
    (x, dx), (y, dy), _ = result
    ratio = None
    if x > dx and y > dy:
        ratio = [(x - dx) / (y + dy), (x + dx) / (y - dy)]
    return {"odd": result, "X_over_Y": ratio}


def centre(arm):
    """Independent angular prediction from raw signed rates on the two admissions."""
    assert RADIUS * float(arm.normal[0]) < 1
    v, w, _ = panel.design()
    _, signs = panel.observe(arm, False)
    score = (v @ signs / 3 * float(equal.D / arm.gain)) ** 2

    def received(y):
        weights = uniform.gate(y, v) * w / float(uniform.P)
        assert abs(weights.sum() - 1) < 1e-12
        return float(weights @ score)

    pole = received(np.zeros(3))
    # Local shift is (pole - local)/4 before the two-copy confirmation.
    return (
        sum((received(axis * RADIUS) - pole) / 4 for axis in np.eye(3))
        * 28
        * 36
        / (RADIUS**2 * float(equal.D**2))
    )


def report():
    tape = (equal.HERE / "equal.json").read_bytes()
    data = json.loads(tape)
    assert data["manifest"] == panel.sky.registration()["manifest"] == equal.SHA
    assert data["n"] == equal.N and Fraction(data["gain"]) == equal.D
    assert data["drive_magnitude"] == "1/36"
    return {
        "manifest": data["manifest"],
        "equal_sha256": sha256(tape).hexdigest(),
        "multiplier_at_ideal_gain": COEFFICIENT,
        "active": forecast(data["banks"]["sharp"]["frames"]),
        "mixed": forecast(data["banks"]["independent"]["frames"]),
        "correlated": forecast(data["banks"]["shared_coin"]["frames"], True),
        "pilot_radius": RADIUS,
        "central_trace": [centre(t) for t in panel.settings()[1:7]],
    }


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")
