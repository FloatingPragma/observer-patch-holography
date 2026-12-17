"""Independent clock predictions from earlier exposures, and checks by exact arithmetic."""

import json
from fractions import Fraction as F
from hashlib import sha256
from math import pi

import numpy as np

from .. import experiment, panel
from . import reader as r

STRENGTH = 4 / (21 * pi)
X = [z * z for z in r.R[1:]]
PRESSURE = np.r_[-11 / 3, np.full(6, 4 / 9)]


def coefficient(radius, c, power):
    """Derivative of the calibrated clock and area pairing for a unit ray."""
    x = radius**2
    h = c * (1 - 2 * x) / 42
    return h + 2 * power * c * c * (h - F(1, 42)) / x


def fixed_weights():
    rows = []
    for power in (0, 1):
        y = [coefficient(a, c, power) for a, c in zip(r.R[1:], r.C[1:], strict=True)]
        rows.append(
            [
                y[i] - ((X[3] - X[i]) * y[0] + (X[i] - X[0]) * y[3]) / (X[3] - X[0])
                for i in (1, 2)
            ]
        )
    choices = [a / (a - b) for a, b in zip(*rows, strict=True)]
    assert choices[0] != choices[1]
    return {
        "two_residuals": [list(map(str, row)) for row in rows],
        "required_exponents": list(map(str, choices)),
    }


def normal_input(source):
    """Seven measured contrasts. Ignore the nominal source and all unsigned signs."""
    frames = source["frames"][:7]
    items = []
    v, w, _ = panel.design()
    coeff = 48 * w * (0.5 - np.sum(v * v, axis=1))
    for f, rec in zip(panel.settings()[:7], frames, strict=True):
        assert list(map(str, f.normal)) == rec["normal"]
        n = rec["trials_per_cell"]
        j = np.array(rec["second_bank"])
        assert np.all(j.sum(axis=1) == n)
        measured = coeff @ experiment.slope(j, n, float(f.gain))
        width = experiment.bound(f, coeff, n)
        np.testing.assert_allclose(
            [measured, width], rec["readings"]["two_clocks"][:2], atol=1e-10, rtol=0
        )
        items.append([measured, width])
    return np.array(items)


def normal_forecast(items):
    def line(x):
        weights = STRENGTH / 6 * ((1 + x) * PRESSURE + x * np.eye(7)[0])
        return [float(weights @ items[:, 0]), float(abs(weights) @ items[:, 1])]

    return [line(float(x)) for x in [0, *X]]


def population(mode, tape, banks):
    """True secant of the tested shutter, conditional on the recorded reference."""
    means = []
    for d, row, c in zip(r.contrasts(mode, banks), tape, r.C, strict=True):
        # Independent exit-four computation, without the absorbing-chain inversion.
        p = 0.5 + d / 2
        prob = p**4 / (p**4 + (1 - p) ** 4)
        duty = row["hits"] / tape[0]["hits"]
        gate = 0.5 + duty * (prob.mean() - 0.5)
        means.append((float(c), gate, 1 - gate))
    result = []
    for x, (c, p, m) in zip(map(float, X), means[1:], strict=True):
        area = 18 * (p - m)
        clock = 9 * c**2 / x * ((p / means[0][1]) ** 2 - (m / means[0][2]) ** 2)
        result.append([area, area + clock])
    return np.array(result)


def calculate():
    journal = json.loads((r.ROOT / "marks.json").read_text())
    src = (r.ROOT.parent / "receipt.json").read_bytes()
    source = json.loads(src)
    assert (
        journal["manifest"]
        == source["manifest"]
        == panel.sky.registration()["manifest"]
    )
    result = {
        "manifest": journal["manifest"],
        "earlier_counts_sha256": sha256(src).hexdigest(),
        "fixed_clock_choices": fixed_weights(),
    }
    banks = list(r.kernels())
    for mode in r.MODES:
        est = r.infer(journal[mode])
        data = {
            "estimates": est.tolist(),
            "residuals": r.residuals(est).tolist(),
            "exact_secant_at_measured_clock": population(
                mode, journal["reference"], banks
            ).tolist(),
        }
        if mode != "shuffle":
            items = normal_input(source[mode])
            data["seven_source_comparisons"] = items.tolist()
            data["central_and_shell_predictions"] = normal_forecast(items)
            data["trace_reversed_00_in_source_units"] = [
                float(PRESSURE @ items[:, 0]),
                float(abs(PRESSURE) @ items[:, 1]),
            ]
        result[mode] = data
    return experiment.rounded(result)


if __name__ == "__main__":
    print(json.dumps(calculate(), indent=2, allow_nan=False))
