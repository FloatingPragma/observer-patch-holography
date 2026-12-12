"""Independent exchange and quadrature checks, including uncalibrated fields."""

import json
from math import pi, sqrt

import numpy as np
import pytest

from . import read


def test_placements_and_receipt():
    saved = json.loads((read.HERE / "record.json").read_bytes())
    assert read.record() == saved
    prep = saved["preparation"]
    labels = prep["charged_labels"].copy()
    assert labels == [1, 5, 5, 3, 4, 3, 4]
    # Reconstruct each write directly, separately from the registered route logic.
    sums = [0] * 6
    charges = [0, 1, 1, 1, 0, -3, -3]
    for i in [*range(6), *range(4, -1, -1)]:
        sums[i] += charges[labels[i + 1]] - charges[labels[i]]
        labels[i], labels[i + 1] = labels[i + 1], labels[i]
    assert sums == [-1] * 6 and labels == prep["preloaded_labels"]
    assert saved["readings"]["phase_changes_radians"] == ["2/27", "1/54", "2/243"]
    assert saved["readings"]["forecast"]["echo_angle_error"] < 0.0031


def compare(g, d, base, delta, phi, relay=False):
    # Four components of a background with an arbitrary unresolved reference.
    # The translation in the early arm is removed when the orders are joined.
    weights = np.array([0.3, 0.01, 0.49, 0.2])
    angles = phi + np.arange(4) * pi / 2
    results = []
    for shift in [0, delta]:
        e = base + shift + np.array([-3.7, -0.8, 1.3, 20.5])
        arms = (
            np.exp(-1j * g * np.array([e**2, (e + d) ** 2]))
            * np.array([1, -1j])[:, None]
            / sqrt(2)
        )
        p = []
        for chi in angles:
            a = np.exp(1j * chi)
            unitary = np.array([[1, 1j * a.conjugate()], [1j * a, 1]]) / sqrt(2)
            probs = abs(unitary @ arms) ** 2
            assert np.max(abs(probs.sum(axis=0) - 1)) < 1e-12
            p.append(probs[1] @ weights)
        if relay:
            # Unknown common return gain and challenge-dependent direct pickup.
            y = -0.073 * np.array(p) + 17.1 - 2 * shift
            results.append([(y[0] - y[2]) / 2, (y[1] - y[3]) / 2])
        else:
            results.append([1 - 2 * p[0], 1 - 2 * p[1]])
    return results


@pytest.mark.parametrize("g_r", [1 / 108, 1 / 100])
def test_two_unknown_clocks(g_r):
    a = compare(1 / 108, -4, -11, 1, pi - 0.01)
    b = compare(g_r, 1, 16, -1, -0.28)
    c = compare(g_r, 1, 4.1, -4 / 9, 1.2, relay=True)
    fit = read.infer(a, b, c)
    assert abs(fit["ratio"] - 108 * g_r) < 1e-11
    assert abs(fit["response"] - 1 / 9) < 1e-10
    with pytest.raises(ValueError):
        read.infer(a, b, [[0, 0], [0, 0]])


def test_lost_axis_and_drift():
    saved = json.loads((read.HERE / "record.json").read_bytes())
    c = saved["readings"]["midpoint_control_per_visibility"]
    assert c[0][0] == c[1][0] and c[0][1] == -c[1][1] != 0
    a = compare(1 / 108, -4, -4, 1, 0)
    b = compare(1 / 108, 1, 5, -1, 0)
    assert abs(read.infer(a, b, c)["response"] - 1 / 9) < 1e-10
    # If the relay's reference changes only on challenge copies it can fake a gain.
    c1 = compare(1 / 108, 1, 4, -4 / 9, 0, relay=True)
    c2 = compare(1 / 108, 1, 4, -4 / 9, -0.002, relay=True)
    assert abs(read.infer(a, b, [c1[0], c2[1]])["response"] - 1 / 9) > 0.01
