"""Check the inference on raw joint records and on adverse controls."""

import json

from mpmath import mp
import pytest

from model.candidate_laws.reciprocal_seam.openwave.row_28.vacuum_balance import (
    first,
    measure,
    optical,
)


def data():
    return json.loads((measure.HERE / "readings.json").read_text())


def test_thermal_bounds_and_precision():
    with mp.workdps(75):
        k = measure.fourier()
        for pair in data()["pairs"]:
            z = pair["registered"]["hit_probabilities"]["00"]
            y = pair["thermal"]["hit_probabilities"]["00"]
            actual = measure.report(z, k, mp.mpf("1e-25"))
            assert actual["S"] < actual["C0"]
            assert actual["thermal_floor"] - actual["S"] > mp.mpf("0.04")
            assert (
                measure.report(y, k, mp.mpf("1e-25"))["decision"] == "excludes ground"
            )
            assert measure.report(z, k, mp.mpf("1e-8"))["decision"] == "inconclusive"
            with pytest.raises(ValueError, match="appointment"):
                measure.report(z[:9], k, mp.mpf("1e-25"))
            flipped = [(p, 1 - mp.mpf(q)) for p, q in z]
            assert (
                measure.report(flipped, k, mp.mpf("1e-25"))["decision"]
                == "excludes ground"
            )
        assert (
            measure.report([(".5", ".5")] * 10, k, mp.mpf("1e-25"))["decision"]
            == "inconclusive"
        )


def test_unknown_linear_phase():
    with mp.workdps(72):
        k = measure.fourier()
        for row in data()["pairs"]:
            z = row["registered"]["hit_probabilities"]["00"]
            rotated = []
            for n, (p, q) in enumerate(z):
                v = mp.mpc(2 * mp.mpf(p) - 1, 2 * mp.mpf(q) - 1) * mp.exp(2j * n)
                rotated.append(((1 + v.real) / 2, (1 + v.imag) / 2))
            old, new = [
                measure.report(bank, k, mp.mpf("1e-25")) for bank in (z, rotated)
            ]
            assert abs(old["S"] - new["S"]) < mp.mpf("1e-40")


def test_calibrated_channels():
    assert all(row["gap"] > 1e-7 for row in first.compare()["pairs"])
    result = optical.run()
    for row in result["rows"]:
        r = row["registered"]
        assert r["exclusion_margin"] > 3e-7 and r["verdict"] == "below thermal floor"
        assert row["thermal"]["verdict"] == "outside ground prediction"
        assert row["step_quarter"]["verdict"] == "outside ground prediction"
        assert row["marked"]["verdict"] == "inconclusive"
    assert result == json.loads((measure.HERE / "optical.json").read_text())


def test_disturbed_loop():
    loops = json.loads(optical.PROBE.read_text())["electric_readings"]
    loops["held_change_in_counter_divisions_seams_by_launch"][0][0] += 1
    with pytest.raises(ValueError, match="inconsistent pulse"):
        optical.calibrate(loops)
