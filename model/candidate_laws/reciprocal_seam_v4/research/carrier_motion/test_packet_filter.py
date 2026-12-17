"""Independent checks on the known list, the affine family, and order reversal."""

import numpy as np
import pytest

from . import packet_filter as f
from . import packet_weyl_audit as audit
from .outer_check import read


def test_forecasts_are_closed_on_both_panels():
    s = f.make()
    assert s == read("packet_filter")
    assert s["sign_sampling"] < 4e-21
    for h, info in s["homes"].items():
        assert info["false_matches"] == {"P": 40, "W": 38}[h]
        assert info["false_complex_matches"] == 0 and info["correct"] == 729
        assert info["separation"] > 2.35e-6 and info["offset_gap"] < 0.000029
        assert info["defect"] < 0.115 and info["offset_radius"] < 0.002085
        assert (
            info["from_electric"]["entries"] == 8748
            and info["from_maxwell"]["entries"] == 5832
        )
        assert info["from_electric"]["largest_gap"] < 3.81e-8
        assert info["from_maxwell"]["largest_gap"] < 2e-6


def test_continuous_box_and_one_sign_ambiguity():
    g = read("packet_grid")
    m = read("packet_map")["homes"]["P"]
    R = np.array(g["allocation"]) / g["scale"]
    x = np.array(m["positions"])
    Z = np.c_[x, np.array(m["certificate"]["terminal"]) @ x - x].T
    for h in range(2):
        cal = read("packet_weyl_signs")
        raw = [np.array(cal["calibration"][s])[0, h] for s in f.NAMES]
        data = np.array(raw) * 2 / f.app.N - 1
        row = data[:, 15, 1]
        # Explicit opposite offsets with indistinguishable single signs.
        a = row @ R
        l, j = np.argsort(abs(a))[-2:]
        d = np.zeros(6)
        d[l] = 0.006
        d[j] = -d[l] * a[l] / a[j]
        assert max(abs(d)) == 0.006 and abs(a @ d) < 1e-14
        assert np.max(abs(R @ d)) < 1 / 9 and np.max(abs(2 * Z @ R @ d)) > 0.0116
        # Real off-list parameters. The six-row inverse has no rounding
        # to a label and also distinguishes the preceding opposites.
        b = data[:, [0, 7, 21]].reshape(9, 6).T
        sample = np.vstack([d, -d, np.linspace(-0.005, 0.004, 6)])
        readings = b @ (1 / 9 + R @ sample.T)

        def quantize(q):
            return np.array(
                [[round(float(z) * f.app.D) for z in row] for row in q], object
            )

        u, error, _ = f.continuous(quantize(b), quantize(readings), g)
        assert np.max(abs(u - sample)) < min(error, 1e-10)


def test_direct_matching_and_coarse_detector_control():
    s = read("packet_filter_signs")
    g = read("packet_grid")
    w = read("packet_weyl_signs")
    R = np.array(g["allocation"]) / g["scale"]
    mu = 1 / 9 + 0.006 * f.CODES @ R.T
    for i in range(2):
        raw = np.array([w["calibration"][k][0][i][15] for k in f.NAMES])
        goals = mu @ (2 * raw / f.app.N - 1)
        signed = 2 * np.array(s["reports"])[:, i] / f.app.N - 1
        # Test every candidate, without sorting or picking the nearest.
        on = abs(signed[:, 4, None, :] - goals)
        off = abs(signed[:, 5, None, :] - goals)
        assert np.all((on[:, :, 1] < 2e-7).sum(axis=1) == 1)
        assert (off[:, :, 1] < 2e-7).sum() == [40, 38][i]
        assert np.min(np.max(off, axis=2)) > 2e-7
        # Wider intervals destroy guaranteed separation.
        assert np.diff(np.sort(goals[:, 1])).min() < 4e-6
        with pytest.raises(AssertionError):
            f.single(np.array([0, 1], object), 1, 1, np.array([0], object))


def test_xp_against_ordered_simplex_integrals():
    check = audit.make(extra=(15,))
    assert (
        check["ordered_complex_comparisons"] == 252 and check["maximum_gap"] < 6.24e-9
    )
