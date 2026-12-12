"""Independent oscillator readout and sensitivity checks on the three-face device."""

import json
import math

import numpy as np
import pytest
from scipy.linalg import expm

from model.candidate_laws.reciprocal_seam.openwave.row_02.light_balance import (
    measure as m,
)

RECORD = json.loads((m.HERE / "light.json").read_text())


def test_rebuild():
    assert m.measure(RECORD["aperture"]) == RECORD
    assert RECORD["static"] == ["355/1008", "391/1008", "145/252"]
    assert (RECORD["direct_AB"], RECORD["predicted_AB"]) == (round(1 / 28, 10),) * 2


def bank(size, powers, work):
    # Independent check by applying both split pulses and the free step
    # in a truncated oscillator basis. The third axis stays in its vacuum.
    lower = np.diag(np.sqrt(np.arange(1, size)), 1)
    steps = np.array([4.0, 7.0])
    omega = np.sqrt(steps - steps**2 / 36)
    theta = 2 * np.arcsin(np.sqrt(steps) / 6)
    z = np.sqrt(np.array(powers) / (36 * omega))
    transform = np.kron(*(expm(v * (lower.T - lower)) for v in z))
    n = np.arange(size)
    turn = np.exp(-1j * (theta[0] * n[:, None] + theta[1] * n)).ravel()

    def experiment(initial, marked):
        launch = np.eye(size**2)[:, initial]
        a = turn * launch / np.sqrt(2)
        b = turn * (-1j * transform @ launch) / np.sqrt(2) * np.exp(-1j * work / 3)
        stay = (a - 1j * transform.T @ b) / np.sqrt(2)
        arrive = (b - 1j * transform @ a) / np.sqrt(2)
        assert abs(np.linalg.norm(stay) ** 2 + np.linalg.norm(arrive) ** 2 - 1) < 1e-13
        return (
            (abs(b) ** 2 + abs(transform @ a) ** 2) / 2 if marked else abs(arrive) ** 2
        )

    return experiment


@pytest.mark.parametrize("size", [8, 12])
@pytest.mark.parametrize(
    "label,powers,work",
    [
        ("AB", [0, 18 / 7], 1 / 28),
        ("AC", [3 / 4, 6], 25 / 112),
        ("BC", [3 / 4, 6 / 7], 3 / 16),
    ],
)
def test_both_pulses(size, label, powers, work):
    run = bank(size, powers, work)
    rec = RECORD["records"][label]
    for key, high, low in [("light", 1, size), ("one_zero", 1, 0), ("vacuum", 0, 0)]:
        if key not in rec:
            continue
        for x, y, direction in [(high, low, "down"), (low, high, "up")]:
            assert abs(run(x, False)[y] - rec[key][direction]) < 2e-14
            assert abs(run(x, True)[y] - rec[key]["marked"]) < 2e-14


def test_what_can_be_inferred():
    d = m.THETA[1] - m.THETA[0]
    with pytest.raises(ValueError):
        m.read(RECORD["records"]["AB"]["light"], d)
    for label, w in [("AC", 25 / 112), ("BC", 3 / 16)]:
        events = RECORD["records"][label]
        light = events["light"]
        assert light["up"] > 0 and w + m.OMEGA[1] - m.OMEGA[0] > 0
        assert abs(m.read(events["opposite_delivery"], d) + w) < 1e-10
        # A copied order cannot produce the two complementary fringes.
        with pytest.raises(ValueError):
            m.read(dict.fromkeys(light, light["marked"]), d)
    # The third route uses the high line and the vacuum instead.
    assert m.read(RECORD["records"]["AB"]["one_zero"], m.THETA[1]) == pytest.approx(
        1 / 28
    )
    for d in (d, m.THETA[1]):
        assert math.sin(d) > 0.22 and math.cos(d) > 0.59
    assert math.hypot(4 / 0.59, 2 / 0.22) < 12
    assert 3 * math.asin(12e-9 / 1e-4) < 0.000361


def test_phase_and_cut_controls():
    # A signed port turn on B between the splitters preserves both populations
    # and all sharp field shifts. The held phase must detect this hidden drive.
    from model.candidate_laws.reciprocal_seam.openwave.row_02.coherent_reference.measure import (
        phases,
    )

    fields, _ = m.geometry(RECORD["aperture"])
    z = (m.step_phase(fields[m.A]), m.step_phase(fields[m.B]))
    for code, offset in ((5, math.pi / 2), (6, math.pi)):
        trial = m.settings((z[0], z[1] * phases(1)[code]), [0, 18 / 7], 1, None)
        assert abs(m.read(trial, m.THETA[1]) - 1 / 28 - offset) < 1e-10
    # Returning a wrong sign from one charged appointment invalidates the local field.
    bad = json.loads(json.dumps(RECORD["aperture"]))
    bad["controls"][1]["magnetic"][1] = "2"
    with pytest.raises(AssertionError):
        m.measure(bad)
