"""Cross-check observed slopes against the generator and independent receipts."""

from hashlib import sha256
import json

import numpy as np

from . import flow_vertex as v

DATA = json.loads(v.OUT.read_bytes())


def test_records_and_reconstruction():
    assert DATA["source_sha256"] == sha256(v.pd.OUT.read_bytes()).hexdigest()
    assert DATA["holders"] == list(v.pd.k.PATH)
    replay = v.report()
    assert replay["manifest_sha256"] == DATA["manifest_sha256"]
    incidence = np.eye(6, 5) - np.eye(6, 5, k=-1)
    for arm, saved in DATA["panels"].items():
        for group, numbers in saved.items():
            for key, expected in numbers.items():
                np.testing.assert_allclose(
                    replay["panels"][arm][group][key], expected, rtol=0, atol=5e-11
                )
        row, read = saved["records"], saved["reading"]
        np.testing.assert_allclose(
            incidence @ row["flux"], row["mixed"], atol=2e-12, rtol=0
        )
        assert read["current_floor"] > 0.60
        assert read["max_phase"] < 2.15 and read["fringe_floor"] > 0.49
        residual = np.array(row["transfers"]) - read["expected_transfers"]
        if arm == "fine":
            assert residual[-1] > 0.000098
        else:
            np.testing.assert_allclose(residual, 0, atol=5e-11)


def test_separate_action_and_recoil():
    # The impulse comes from a distinct preparation of two lowers.
    launch = json.loads(v.pd.fp.OUT.read_bytes())["cases"][0]
    chi = v.pd.fp.contrast(*launch["rates"]["0125"][:2]) / 36
    pitch = 2 * np.sin(np.pi * np.arange(1, 6) / 12)
    for arm, saved in DATA["panels"].items():
        read = saved["reading"]
        g = np.pi / 4 * (0.8 if arm == "transport" else 1)
        np.testing.assert_allclose(read["wave_number"], pitch, atol=1e-10, rtol=0)
        assert abs(read["exchange"] - g) < 1e-10
        expected = g * pitch**2 + chi * (12 - 3 * pitch**2)
        np.testing.assert_allclose(read["forecast"], expected, rtol=0, atol=2e-10)
        if arm == "fine":
            expected[-1] += 1 / 36
        np.testing.assert_allclose(
            read["mixed_action"], np.diag(expected), atol=2e-10, rtol=0
        )
        if arm == "fine":
            assert read["electric"][-1] > 0.0438
        else:
            np.testing.assert_allclose(read["electric"], chi, atol=1e-10, rtol=0)


def test_zero_motion_and_blind_mode():
    # With only A, the cell ruler has zero rank at any electric price.
    row = DATA["panels"]["native"]["records"]
    with np.testing.assert_raises(np.linalg.LinAlgError):
        v.recover(dict(row, flux=np.zeros((5, 5)), mixed=np.zeros((6, 5))))
    # A common bypass phase and visibility disappear from the price but not
    # from an absolute transfer forecast without gain calibration.
    bright = np.array(row["bright"])
    z = (2 * bright[0] - 1) - 1j * (2 * bright[1] - 1)
    changed = z * 0.8 * np.exp(0.9j)
    result = v.recover(
        dict(row, bright=[(1 + changed.real) / 2, (1 - changed.imag) / 2])
    )
    np.testing.assert_allclose(result["electric"], 1 / 108, atol=1e-10, rtol=0)
    np.testing.assert_allclose(
        result["expected_transfers"],
        0.64 * np.array(row["transfers"]),
        atol=1e-10,
        rtol=0,
    )
