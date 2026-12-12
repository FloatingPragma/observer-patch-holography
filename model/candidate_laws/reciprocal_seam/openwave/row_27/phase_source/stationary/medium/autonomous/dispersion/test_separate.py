"""Check rank, held detector and controls against the causal replay."""

import numpy as np
from fractions import Fraction as Q
from model.candidate_laws.reciprocal_seam.openwave.row_27.phase_source.stationary.medium.autonomous.dispersion import (
    separate as d,
)


def test_rank():
    obj = d.run()
    lower, upper = d.certificate()
    assert Q(-475, 1000000) < lower < obj["determinant"] < upper < Q(-474, 1000000)
    assert 971 < obj["amplification"] < 972
    for j, (b, g) in enumerate([(0, False), (1, False), (0, True), (1, True)]):
        for i, x in enumerate(obj["lines"]):
            lower, upper = d.bounds(d.BANDS[b], (Q(x), Q(x)), g)
            v = obj["matrix"][j][i + 1]
            assert float(lower) - 1e-14 < v < float(upper) + 1e-14


def test_prediction_and_other_ordering():
    obj = d.run()
    matrix = np.array(obj["matrix"])
    for label, row in obj["records"].items():
        assert abs(row["error"]) < 5e-16
        expected = 1e-5 if label.endswith("_control") else 0.0
        assert abs(row["common"] - expected) < 7e-14
        # Hold the second bearing instead.
        take = [2, 0, 3]
        other = np.linalg.solve(matrix[take], np.array(row["observed"])[take])
        assert abs(other[0] - expected) < 1e-13
        assert abs(matrix[1] @ other - row["observed"][1]) < 1e-15
