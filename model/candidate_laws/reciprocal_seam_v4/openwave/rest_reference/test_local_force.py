"""Check local recoil, guard isolation, signed phase and independent curvature."""

from itertools import product
import json
from pathlib import Path

import numpy as np
import pytest

from ...runner import check
from . import local_force as f

DATA = json.loads(Path(f.__file__).with_suffix(".json").read_bytes())


def test_replay():
    check(f.read(), DATA)
    assert abs(DATA["native"]["fit"]["inertia"] - 2) < 1e-12
    assert abs(DATA["changed_contact"]["fit"]["inertia"] - 2 * np.sqrt(3)) < 1e-12


def test_forward_cone_and_phase_reversal():
    for key in ("native", "changed_contact"):
        trials = DATA[key]["releases"]
        for offset in range(-2, 3):
            loc = {
                x["coherence"]: np.array(x["location"])
                for x in trials
                if x["offset"] == offset
            }
            for p in loc.values():
                np.testing.assert_array_equal(p[[0, 5, 6]], 0)
            np.testing.assert_allclose(loc[-1][1:5], loc[1][4:0:-1], atol=1e-14)
            np.testing.assert_allclose((loc[1] + loc[-1]) / 2, loc[0], atol=1e-14)
            assert abs(loc[0] @ np.arange(7) - 2.5) < 1e-14
            if offset:
                p = loc[1]
                shift = p @ np.arange(7) - 2.5
                assert shift * offset < 0
                assert (
                    abs(shift + (1 + 2 * (p[1] + p[4])) * (p[1] + p[2] - 0.5)) < 1e-14
                )
        with pytest.raises(ValueError):
            f.invert([0, 0.25, 0.25, 0.25, 0.25, 0, 0])


def test_pulse_transfer_and_curvature():
    # Reconstruct the infinite alternating symbol from the two finite impulse
    # responses. No stationary-axis estimate, plane preparation or supplied g.
    chart = f.force.wiring()
    for rate, name in [(np.pi / 4, "native"), (np.pi / 6, "changed_contact")]:
        free = f.force.apparatus(chart, 0, rate)
        columns = np.column_stack([free(np.eye(7)[j], 2) for j in (2, 3)])
        np.testing.assert_array_equal(columns[[0, 5, 6]], 0)

        def modes(k):
            a = columns[2] + np.exp(-1j * k) * columns[4]
            b = columns[3] + np.exp(1j * k) * columns[1]
            op = np.stack([a, b])
            np.testing.assert_allclose(op @ op.conj().T, np.eye(2), atol=1e-14)
            eig, vec = np.linalg.eig(op)
            low = np.argmax(abs(vec[0] + vec[1]))
            return eig[low], eig[1 - low]

        lo, hi = modes(0)
        expected = DATA[name]["fit"]
        assert abs(hi / lo - np.exp(-1j * expected["gap"])) < 1e-13
        step = 0.0005
        curvature = -np.angle(modes(step)[0] * modes(-step)[0] / lo**2) / step**2
        assert abs(curvature - 1 / expected["inertia"]) < 1e-7
        for start in (2, 3):
            shifted = f.pulse(free, start, phase=0.57)
            for k, row in enumerate(shifted):
                z = complex(*row["relative"])
                assert abs(z - np.exp(-2j * rate * k)) < 1e-13


def test_detector_and_branch_controls():
    native = DATA["native"]
    last = native["sharp"][0][2]
    assert abs(complex(*last["relative"]) + 1) < 1e-13
    # Copying the terminal location keeps the histogram and kills this beat.
    diagonal = np.array(last["location"])[1:5]
    assert abs(diagonal @ [-1, 1, -1, 1]) < 1e-14
    # A different turn with the same single-pulse transfer and imbalance.
    fit = native["fit"]
    w = np.hypot(fit["g"], 4 * fit["chi"])
    scale = (np.pi - w) / w
    alias = dict(g=fit["g"] * scale, chi=fit["chi"] * scale)
    np.testing.assert_allclose(
        f.predict(alias, 1, 1), native["releases"][0]["location"], atol=1e-14
    )
    assert abs(np.exp(-2j * alias["g"]) - np.exp(-2j * fit["g"])) > 1.9


def test_finite_errors():
    for name in ("native", "changed_contact"):
        result = DATA[name]
        p = np.array(result["releases"][0]["location"])
        bounds = result["resolution"]
        for changes in product((-1, 1), repeat=4):
            q = p.copy()
            q[1:5] += 1e-5 * np.array(changes)
            fit = f.invert(q)
            for label in ("g", "chi", "gap", "inertia"):
                lo, hi = bounds[label]
                assert lo <= fit[label] <= hi
        assert bounds["relative_phase_error"] < 0.000227
