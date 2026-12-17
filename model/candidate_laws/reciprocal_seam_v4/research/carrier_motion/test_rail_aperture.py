"""Can the two named receivers and their two auxiliary comparisons see every change?"""

import numpy as np
import pytest
import sympy as sy

from . import rail_aperture as ap
from .rail_motion import read


def test_receipt_and_usable_interval():
    result = read("rail_aperture")
    assert result == ap.make()
    assert result["calibration"]["four_tap_rank_at_12_and_13"] == [26, 27]
    for row in result["decoders"].values():
        assert int(row["scaled_determinant"]) != 0
        errors = row["delayed"]
        assert errors["inverse_norm_upper"] <= 802
        assert errors["integer_curl_abs_noise_strict_millionths"] >= 56
    for entry in result["records"].values():
        assert entry["held_per_decoder"] == 193 * 52 - 27


def test_static_alternative_and_omitted_pair():
    m, edges, _, taps, shots, p = ap.setup()
    g = p.T @ p
    a = -p @ g
    t = 18 * np.eye(27, dtype=object) - g
    # The gradient of a vertex signal changes opening values but has no loop circulation.
    potential = np.array(
        [int(i == edges[1][0]) - int(j == edges[1][0]) for i, j in edges], dtype=object
    )
    assert any(potential) and not any(p.T @ potential)
    e = shots["joint"]
    assert np.array_equal(p.T @ (e + potential), p.T @ e)
    # Each hidden eigenvector stays hidden at the main pair under every polynomial.
    blind = []
    for v in (6, 7):
        (u,) = (sy.Matrix(g) - v * sy.eye(27)).nullspace()
        field = sy.Matrix(p) * u
        assert field[taps["near"]] == field[taps["far"]] == 0
        blind.append([field[taps[k]] for k in ("isolated", "connected")])
    assert sy.Matrix(blind).det() != 0
    # A corruption outside the inverted panel breaks the second visit.
    b = a @ t
    bad = next(
        i for i, v in enumerate(b) if i not in m["first_increment_panel"] and any(v)
    )
    b[bad] *= -1
    with pytest.raises(ValueError, match="incompatible"):
        ap.calibrate(a, b, m["first_increment_panel"])
