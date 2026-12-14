"""Mathematical controls, plus the independent six-holder source receipt."""

from fractions import Fraction as F
import json
from math import pi
import pytest

from . import angular_area as a


def test_receipt():
    data = a.receipt()
    assert json.loads(json.dumps(data, default=str)) == json.loads(a.OUT.read_text())
    assert data["inner_over_middle"] == [2, F(15, 11), F(35, 31)]
    rows = data["source_and_conditional_predictions"]
    for name in ("inner", "middle"):
        assert rows[name]["total"] == F(1, 3)
        assert rows[name]["delta_pressure"] == [0] * 6
    assert rows["inner"]["summed_pressure_A_B"] == [F(1, 3), -F(1, 3)]
    assert rows["middle"]["summed_pressure_A_B"] == [-F(1, 3), F(1, 3)]
    assert data["independent_geometry_readings"] is None
    assert data["physical_stress_per_score"] is None
    assert data["ordinary_area_calibration"] is None
    ctrl = data["mathematical_controls_only"]
    assert ctrl["recovered_interval"] == (F(449, 450000), F(451, 450000))
    assert ctrl["replace_middle_by_inner"] is None
    # A null with finite resolution still admits arbitrarily weak coupling.
    assert ctrl["no_geometric_response"] == (0, F(1, 450000))
    assert ctrl["same_exterior_delta_length"] == 0
    assert ctrl["delta_length_halfway"] == F(-81, 22528)
    assert ctrl["delta_volume_over_4pi"] == F(256, 165165)
    scale = data["conditional_scale_test"]
    assert 711 < scale["ratio"] < 712
    lo, h = scale["inner_outer_residuals_per_count"]
    assert abs(lo + h) < 1e-14 and 0.056 < h < 0.0561
    z = scale["minimax_L_over_tau_at_G2"]
    assert (
        abs(
            6 * scale["G2_required_L_alpha"] * z * z
            + pi * z
            - 14 * scale["G2_required_L_alpha"]
        )
        < 1e-14
    )


def test_positive_and_null_geometry():
    # Synthetic enclosed response m(x) = 4 min((x/b)^3,1).
    # The control integrates x m(x) from 0 to each j, without the source data.
    b2 = F(5, 12)
    predicted = [2 * (j * j - b2) + 4 * b2 / 5 for j in a.RADII]
    assert predicted == [F(3, 2), F(15, 2), F(35, 2)]
    assert a.common_gain([(1, 0, (0, 0))]) == (0, None)
    assert a.common_gain([(1, 0, (1, 1))]) is None
    assert a.common_gain([(1, 1, (0, 0))]) is None
    assert a.common_gain([(1, -1, (-3, -3)), (2, 8, (3, 3))]) == (1, 1)
    with pytest.raises(ValueError):
        a.common_gain([(0, 1, (0, 1))])


def test_error_bounds():
    for n in (1, 2, 3):
        # E[(r/R)^(2n)] under density 3r²/R³
        lo, hi = a.single_shell(F(5, 7) ** n, 0, 6 if n == 3 else 0)
        assert hi == F(3, 2 * n + 3)
        if n < 3:
            assert lo == hi
    with pytest.raises(ValueError):
        a.single_shell(0, -1, 1)
    for count in (2, 4, 8):
        radii = [(F(i, count),) * 2 for i in range(count + 1)]
        low, high = a.volume_bounds(radii, [(F(1, count),) * 2] * count)
        assert low < 1 < high and high - low == F(3, count)
    with pytest.raises(ValueError):
        a.volume_bounds([(0, 0), (0, 1)], [(1, 1)])


def test_contact_codes():
    # Columns represent three possible full reports for a given first colour.
    import numpy as np

    # Time: second and third rows coincide for every allowed input.
    full = np.array([[2, 0], [0, 1], [0, 1]])
    temporal = np.array([[1, 0, 1], [0, 1, 0]]) @ full
    assert np.array_equal(np.array([[1, -1], [0, 1], [0, 1]]) @ temporal, full)
    # Across: fixed orientation alone admits an exact code.
    # Reversing the orientation reveals the missing column.
    short = np.array([[1, 0, 1], [0, 1, 0], [1, 1, 0], [0, 0, 1]])
    assert np.array_equal(short[:2, 0], short[:2, 2])
    reconstruct = np.array([[1, 0, 0, -1], [0, 1, 0, 0], [0, 0, 0, 1]])
    assert np.array_equal(reconstruct @ short, np.eye(3))
    assert np.array_equal(
        np.kron(reconstruct, reconstruct) @ np.kron(short, short), np.eye(9)
    )


def test_radial_blindness():
    for target in [
        (0, 0, 0),
        (1, 0, 0),
        (0, 1, 0),
        (0, 0, 1),
        (F(9, 2000), F(45, 16000), F(35, 18000)),
    ]:
        control = a.radial_control(target)
        c = control["radius_coefficients"]
        if max(target) < 1:
            assert control["bound_on_abs_drdl_minus_one_per_abs_t"] < 128
        # Differentiate the exact proper volume and rim at fixed radial length.
        for j, b in enumerate(target, 1):
            volume = sum(6 * v * j ** (2 * k) / (2 * k + 3) for k, v in enumerate(c, 1))
            rim = sum(v * j ** (2 * k) for k, v in enumerate(c, 1))
            assert volume - 3 * rim == b
    with pytest.raises(ValueError):
        a.interpolate([1, 1, 4], (0, 0, 1))
