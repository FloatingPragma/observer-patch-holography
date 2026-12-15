"""Finite geometric identities on all tensor columns and a prepared beam challenge."""

import json
import numpy as np
import sympy as sp
from . import tetra_probe as p

d = p.d


def test_rest_selector_and_held_on_every_symmetric_input():
    g = d.pack(d.METRIC)
    trace_map = 30 * sp.eye(10) - 12 * g * g.T
    assert trace_map.det() != 0
    coeff = json.loads(p.OUT.read_bytes())
    for menu, data in [
        (p.MOVING, coeff["diamonds"][-1]),
        (p.PENCILS, coeff["pencils"]),
    ]:
        use = d.design(menu[:10])
        held = d.design(menu[10:])
        row = sp.Matrix([list(map(sp.Rational, data["decode"]["held_weights"]))])
        assert sp.simplify(row * use - held).is_zero_matrix
        if menu is p.PENCILS:
            assert (use[1:, :] * g).is_zero_matrix
            assert use[1:, :].rank() == 9
            use[1:, :] = 30 * use[1:, :]
        matrix = p.inverse(menu)
        assert sp.simplify(matrix * use - trace_map).is_zero_matrix
        assert matrix[0, 5:].is_zero_matrix
        assert all(matrix[0, i] != 0 for i in range(5))
        assert matrix[0, 0] == (-30 if menu is p.MOVING else -18)
        assert matrix[0, 1:5] == sp.ones(1, 4) * (
            3 if menu is p.MOVING else sp.Rational(3, 10)
        )
    # Adding an arbitrary multiple of the metric is invisible to every pencil.
    assert trace_map * g == -18 * g


def test_sharp_design_and_directional_control():
    target = sp.diag(18, 12, 12, 12)
    assert target.is_positive_definite and sp.trace(d.METRIC * target) > 0
    t = sp.Matrix(p.TETRA)
    assert t.T * t == 4 * sp.eye(3) and t.T * sp.ones(4, 1) == sp.zeros(3, 1)
    assert t * t.T == 4 * sp.eye(4) - sp.ones(4)
    blind = d.pack(sp.diag(0, 1, -1, 0))
    for menu in [p.MOVING, p.PENCILS]:
        response = d.design(menu) * blind
        assert response[:5, 0].is_zero_matrix
        assert response[5] > 0 and response[-1] < 0


def test_signed_v4_signal_and_reserved_frame():
    seen = p.report()
    saved = json.loads(p.OUT.read_bytes())

    def match(x, y):
        if isinstance(x, dict):
            assert x.keys() == y.keys()
            for i in x:
                match(x[i], y[i])
        elif isinstance(x, list):
            for a, b in zip(x, y, strict=True):
                match(a, b)
        elif isinstance(x, str) or x is None:
            assert x == y
        else:
            np.testing.assert_allclose(x, y, atol=2e-9, rtol=1e-9)

    match(seen, saved)
    rho = np.array([1, -1, 0, 0, 1, 0, 0, 0, 0, 0])
    for trials, menu in [(seen["diamonds"], p.MOVING), ([seen["pencils"]], p.PENCILS)]:
        theory = np.asarray(d.design(menu), float) @ rho
        for trial in trials:
            np.testing.assert_allclose(
                [x["gradient"] for x in trial["readings"]], theory, atol=2e-10, rtol=0
            )
        errs = [
            abs(trial["decode"]["held_prediction"] - trial["decode"]["held_power"])
            for trial in trials
        ]
        assert all(b < a for a, b in zip(errs, errs[1:], strict=False))
        assert errs[-1] < (0.0021 if menu is p.MOVING else 1e-9)
        np.testing.assert_allclose(
            trials[-1]["decode"]["tensor"],
            rho,
            rtol=0,
            atol=0.003 if menu is p.MOVING else 1e-9,
        )
    control = np.array(seen["control_xy"])
    assert np.max(abs(control[:5])) < 1e-10
    assert control[5] > 0.56 and control[-1] < -0.56
