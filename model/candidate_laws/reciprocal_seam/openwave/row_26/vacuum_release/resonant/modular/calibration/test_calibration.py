"""Check the directions and both ways the independent calibrations can fail."""

import json
from itertools import product
from math import log
from pathlib import Path
from model.candidate_laws.reciprocal_seam.openwave.row_26.vacuum_release.resonant.modular.calibration.check import read


def test_independent_even_at_error_extremes():
    data = read()
    assert json.loads((Path(__file__).parent / "readings.json").read_text()) == data
    a, b = data["readings"].values()
    dx, dy = data["per_row_absolute_budget"]
    # The determinant is affine in each scalar separately.
    for p, q, u, v in product((-1, 1), repeat=4):
        det = (a["work"]+p*dx)*(b["overlap_derivative"]+q*dy)-u*v*dx*dy
        assert det < -data["determinant_magnitude_lower_bound"]


def test_calibration_controls():
    beta = log(3/2)
    a, b = read()["readings"].values()

    def residual(row, gain, strain):
        return gain*row["work"] + strain*row["overlap_derivative"] - row["entropy_slope"]

    assert residual(a, beta, 1) == 0
    assert abs(residual(b, beta, 1)) > 0.066
    assert residual(b, 0, 0) == 0
    assert abs(residual(a, 0, 0)) > 0.00338
