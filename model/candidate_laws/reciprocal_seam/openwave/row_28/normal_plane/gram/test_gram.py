"""Independent velocity mixtures, a false origin and the exact determinant test."""

import json
from math import log

import sympy as sp

from model.candidate_laws.reciprocal_seam.openwave.row_28.normal_plane.gram import read


def test_receipt():
    result = read.run()
    assert json.loads(json.dumps(result, default=str)) == json.loads(
        read.FILE.read_bytes()
    )
    trial = result["trial"]
    assert trial["cleared_violation_floor"] > 466
    assert trial["third_volume_ratio"] > trial["third_volume_ceiling"] > 0


def test_velocity_reversal_and_mix():
    h = sp.Rational(5, 4)
    # Deliberately change the size, signs and orientation of the three launches.
    for v in (sp.eye(3), sp.Matrix([[-2, 1, 0], [0, 3, 5], [2, 0, 1]])):
        assert v.det() != 0
        for count in (0, 1, 3):
            observed = read.control([h] * count + [1] * (3 - count), v)
            assert (
                abs(observed["lambda_times_interval_squared"] - count * log(2) ** 2)
                < 1e-11
            )


def test_wrong_origin():
    # An inertial cloud already separated at zero matches two epochs on a
    # negative-curvature branch. The third reading separates them.
    g = [((1 + t) * sp.eye(3) / 2) ** 2 for t in range(4)]
    assert g[0] != sp.zeros(3)
    assert read.decode(g[1], g[2])[0] == [sp.Rational(9, 16)] * 3
    predicted = read.prediction(g[1], g[2])
    assert predicted == sp.Rational(25, 16) * sp.eye(3)
    assert g[3] == 4 * sp.eye(3)


def test_determinant_bound_can_be_strict():
    # A rotated receiver triad at 2T can make A nonsymmetric while keeping
    # every Gram reading. All gaps and matrix comparisons here are exact.
    a = sp.diag(2, 3, 4)
    rot = sp.Matrix([[399, 40, 0], [-40, 399, 0], [0, 0, 401]]) / 401
    assert rot.T * rot == sp.eye(3)
    b = rot * a
    assert all(x.is_real and x > 1 for x in b.eigenvals())
    k = b.T * b - sp.eye(3)
    assert 0 < k.det() < (b * b - sp.eye(3)).det()
    assert read.prediction(sp.eye(3), b.T * b) == k.T * k
