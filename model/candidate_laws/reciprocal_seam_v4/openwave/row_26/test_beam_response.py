"""Verify the conservation constraints independently of the field solver."""

from itertools import permutations, product
import json
from pathlib import Path

import numpy as np
import sympy as sp

from . import beam_response as r


def test_nulls_and_all_response_entries():
    # Unknown response is a 10 x 10 matrix on symmetric tensors. A column
    # for each input component gives 100 parameters, including trace response.
    rays = r.directions()
    cols = r.columns()
    assert cols[:, :9].rank() == 9 and all(r.multipliers())
    assert cols[:, :9] * r.multipliers() == cols[:, 9]
    eta = sp.diag(-1, 1, 1, 1)
    eq = []
    for j, n in enumerate(rays):
        k = sp.Matrix((1, *n))
        assert k.dot(eta * k) == 0
        aa = sp.Matrix(r.gradients(n))
        assert aa.rank() == 3 and aa * k == sp.zeros(3, 1)
        for a in aa.tolist():
            div = sp.Matrix(
                4,
                10,
                lambda v, i: sum(
                    a[h] for h in range(4) if tuple(sorted((h, v))) == r.AXES[i]
                ),
            )
            assert div * cols[:, j] == sp.zeros(4, 1)
            eq.append(sp.kronecker_product(cols[:, j].T, div))
    matrix = sp.Matrix.vstack(*eq)
    assert matrix[:108, :].rank() == 81
    assert matrix.rank() == 89
    # Trace-only additions and one universal multiplier exhaust the kernel.
    trace = sp.Matrix([[eta[i, j] for i, j in r.AXES]])
    missing = sp.kronecker_product(trace.T, sp.eye(10))
    allowed = missing.row_join(sp.eye(10).vec())
    assert allowed.rank() == 11 and matrix * allowed == sp.zeros(120, 11)


def test_extra_direction_and_positive_vacuum_rule():
    # The original 30 rays cannot span xyz. Complete the new ray's orbit for
    # positive isotropic vacuum averaging, separately from signed drives.
    old = r.sky()[:-1]
    assert all(sp.prod(n) == 0 for n in old)
    assert r.coefficients(old, 3)[1].rank() == 15
    orbit = sorted(
        {
            tuple(s * x for s, x in zip(sign, ray, strict=True))
            for sign in product((-1, 1), repeat=3)
            for ray in permutations(r.LAST)
        }
    )
    assert len(orbit) == 24 and r.coefficients(old + orbit, 3)[1].rank() == 16
    for d, target in [(0, 1), (2, r.Q(1, 3)), (4, r.Q(1, 5))]:
        assert (
            r.Q(13, 40) * sum(n[0] ** d for n in old[:6]) / 6
            + r.Q(27, 40) * sum(n[0] ** d for n in orbit) / 24
        ) == target


def test_sign_products_off_grid():
    pts = np.array([[0.0313, -0.012, 0.062, 0.03], [0.061, 0.015, -0.039, -0.022]])
    g = r.beam.GUIDE
    contact = 2 * g.ordered(g.tapes(4)).imag
    p, q = r.signed(pts, 512, contact, r.fields())
    actual = (p * q) @ np.r_[r.beam.SIGN, -r.beam.SIGN]
    expected = []
    for n in r.directions():
        delta = (pts[0] - pts[1]) @ np.array([1, *[-x for x in n]], float)
        for a in r.gradients(n):
            expected.append(
                -(delta**2) * float(pts.sum(axis=0) @ np.array(a, float)) / 4
            )
    assert np.allclose(actual, expected, atol=2e-15, rtol=0)


def test_receipt_and_frozen_turn():
    d = r.report()
    saved = json.loads(Path(r.__file__).with_suffix(".json").read_bytes())
    assert d["source_sha256"] == saved["source_sha256"]
    for panel in d["observations"]:
        assert panel["max_derivative_error"] < 1e-10
        assert panel["max_diagonal"] < 1e-14
    assert d["frozen_turn"]["largest_measured_component"] == 0
    assert d["frozen_turn"]["max_derivative_error"] == 1
