"""Physical branches are hypotheses. Test only the finite detector implications."""

import json

import pytest
import sympy as sp

from model.candidate_laws.reciprocal_seam.openwave.row_26.operational_coarea.rotating_rim.local_calibration.calibrate import (
    B,
    BOUNDS,
    RIM,
    conversions,
    excludes,
    observations,
    read,
    verify,
)


def test_signed_comparisons_and_bounds():
    verify()


def test_passing_symmetric_control():
    p, a, m = read()[59]
    for squares in conversions(p, a, m, p[0]).values():
        area = squares.applyfunc(sp.sqrt)
        gap = area[0, 1] - area[0, 0]
        assert gap > 0 and (gap * sp.eye(3) + area) * B == sp.zeros(3, 2)
        assert not excludes(squares, min(BOUNDS.values()))


def test_clock_predictions_and_unmeasured_depth():
    _, a, m = read()[22]
    for i in range(3):
        # Ratio for the sheet and squared ratio for a uniform-depth scalar layer.
        j = (i + 1) % 3
        r2 = 4 * a[i, i] / a[j, i]
        assert (r2 > 1) == (i != 1)
        if i == 0:
            assert sp.Rational(1736, 1000) ** 2 < r2 < sp.Rational(1737, 1000) ** 2
            assert sp.Rational(1317, 1000) ** 4 < r2 < sp.Rational(1318, 1000) ** 4
    # Two positive lapse choices give identical kinetic and optical records
    # when the normalized optical depth may change from cell to cell.
    for k in (1, 2):
        for q, w in zip(a, m, strict=True):
            depth = sp.sqrt(27 / q) * w / k**2
            assert depth > 0 and sp.sqrt(q / 27) * k**2 * depth == w


def test_held_pulse_can_fail():
    s = json.loads((RIM / "readings.json").read_bytes())["stars"][1]
    v = json.loads((RIM.parent / "optical_horizon/readings.json").read_bytes())[
        "surveys"
    ][1]
    v["panels"][0]["cells"][0]["oriented_counts"][0][-1] += 10**8
    with pytest.raises(AssertionError):
        observations(s, v)
