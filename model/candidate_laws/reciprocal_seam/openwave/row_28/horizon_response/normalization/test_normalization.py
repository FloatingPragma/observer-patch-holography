"""Independent Gram, exact sign and interior-section tests."""

from itertools import combinations
import json

import sympy as sp

from . import read as r


def test_signs_and_reserved():
    saved = json.loads((r.HERE / "record.json").read_bytes())
    assert saved == r.read()
    i = sp.eye(2)
    axes = [
        sp.Matrix([[0, 1], [1, 0]]),
        sp.Matrix([[0, -sp.I], [sp.I, 0]]),
        sp.diag(1, -1),
    ]
    labels = {r.REFERENCE: i / 2}
    for name, p in zip(r.AXES, axes, strict=True):
        for key, sign in (("+", 1), ("-", -1)):
            labels[key + name] = (i + sign * p) / 2
    for a, b in combinations(labels, 2):
        joint = saved["joint_sign_probabilities"]
        assert r.compare(joint, a, b) == (labels[a] * labels[b]).trace()
    assert saved["extra_axis"]["x_orthogonal_pairs"] == [[0, 3], [8, 11]]


def test_gram_obstruction():
    # Ordered bearings A+, A-, B+, B-, pole. Two correlations are free.
    d, rho, tau = sp.symbols("d rho tau")
    g = sp.ones(5) * d + sp.eye(5) * (1 - d)
    g[0, 1] = g[1, 0] = rho
    g[2, 3] = g[3, 2] = tau
    x, y = (1 - rho) / 2, (1 - tau) / 2
    s = 2 - x - y
    for sign in (1, -1):
        v = (
            sp.Matrix(
                [
                    [1, -1, 0, 0, 0],
                    [0, 0, 1, -1, 0],
                    [0, 0, 0, 0, 2],
                    [1, 1, sign, sign, 0],
                ]
            )
            / 2
        )
        det = (v * g * v.T).det()
        assert sp.expand(det - x * y * (s + sign * 2 * d - (1 + sign) ** 2 * d**2)) == 0
    # Six pair means from the twelve ports. The equal-distance subspace
    # of their Gram matrix already has dimension five.
    a, b = sp.symbols("a b")
    gram = sp.eye(6) * (a - b) + sp.ones(6) * b
    contrast = sp.eye(6)[:5, :] - sp.ones(5, 1) * sp.eye(6)[5, :]
    assert contrast.rank() == 5 and contrast * gram == (a - b) * contrast


def test_four_markers_can_be_inside():
    # q = 1/2, equal angular correlations d = 1/3 on all cross pairs.
    q = sp.Rational(1, 2)
    d = q / (1 + q)
    w = sp.sqrt(1 - d)
    v = sp.Matrix(
        [
            [w, 0, sp.sqrt(d)],
            [-w, 0, sp.sqrt(d)],
            [0, w, sp.sqrt(d)],
            [0, -w, sp.sqrt(d)],
        ]
    )
    dot = q**2 * sp.ones(4) + (1 - q**2) * v * v.T
    assert dot == sp.Matrix([[1, 0, q, q], [0, 1, q, q], [q, q, 1, 0], [q, q, 0, 1]])


def test_square_root_control():
    # The square roots of the same 2-by-2 sign tables in the Hilbert-Schmidt sphere.
    i = sp.eye(2)
    x = sp.Matrix([[0, 1], [1, 0]])
    z = sp.diag(1, -1)
    home = i / sp.sqrt(2)
    a, b = (i + x) / 2, (i + z) / 2
    assert (home * a).trace() == 1 / sp.sqrt(2)
    assert (a * b).trace() == sp.Rational(1, 2)
    assert a * a == a and b * b == b and home * home == i / 2
    assert (
        r.geometric_control(0.0)["radial_cos"]
        == r.geometric_control(0.0)["transverse_cos"]
    )
