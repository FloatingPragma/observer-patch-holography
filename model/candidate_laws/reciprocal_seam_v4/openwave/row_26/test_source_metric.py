"""Recover the source metric from terminal tables and an independent immersion."""

import json

import numpy as np

from . import source_metric as sm
from . import source_arms as arms


def cone(data):
    # One flat (+,+,-) block per outcome. Rotate each at the reference
    # angle to zero. Tangents are (d sqrt p, sqrt p dθ, d sqrt p).
    p, dp, d2p, _, a, b = data
    r = np.sqrt(p)
    dr = dp / (2 * r[:, None])
    ddr = (d2p - 2 * sm.outer(dr, dr)) / (2 * r[:, None, None])
    tangent = np.vstack([dr, r[:, None] * a, dr])
    hess = np.concatenate(
        [
            ddr - r[:, None, None] * sm.outer(a, a),
            r[:, None, None] * b + sm.outer(a, dr) + sm.outer(dr, a),
            ddr,
        ]
    ).reshape(-1, 9)
    signature = np.repeat([1.0, 1.0, -1.0], len(r))
    dual = tangent.T * signature
    g = dual @ tangent
    normal = hess - tangent @ np.linalg.solve(g, dual @ hess)
    w = normal.reshape(-1, 3, 3) @ np.linalg.inv(g)
    return signature @ (
        np.trace(w, axis1=1, axis2=2) ** 2 - np.trace(w @ w, axis1=1, axis2=2)
    )


def test_invariant_and_held_tables():
    saved = json.loads(sm.OUT.read_bytes())
    for info, (key, forms) in zip(saved["panels"], arms.observed(), strict=True):
        result = sm.run(*key)
        assert result["max_held_error"] < 1e-13
        for field in ("frequencies", "held", "held_curvatures"):
            np.testing.assert_allclose(
                info[field], result[field], rtol=2e-7, atol=1e-12
            )
        assert min(col[1] for col in result["held_curvatures"]) > 0
        assert result["stops"]["16"]["derivative"] < 0
        s = info["stops"]["12"]
        for h, target in (
            (0, [s["scalar"], s["derivative"]]),
            (1 / 24, s["finite_half_step"]),
            (1 / 12, s["finite_step"]),
        ):
            data = sm.records(forms, 1e-16j, h, arms.ZERO)
            v = cone(data)
            np.testing.assert_allclose([v.real, v.imag * 1e16], target, rtol=1e-7)
            assert v.imag > 0
            if h == 0:
                p, _, _, u, a, _ = data
                np.testing.assert_allclose(
                    sm.metric(data).imag * 1e16,
                    -3 * a.real.T @ ((p * u).real[:, None] * a.real),
                    rtol=3e-8,
                    atol=3e-12,
                )
