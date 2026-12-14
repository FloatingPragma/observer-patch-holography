"""Independent checks of the short links and the six-distance exclusion."""

import json
import numpy as np
from . import reciprocity as r
from ...runner import check


def test_receipt():
    d = r.run()
    check(d, json.loads(r.OUT.read_bytes()))
    assert d["exact"]["excluded_margin"] > 0.0725
    assert d["bounded"]["required_min_one_minus_inverse_z"] > 0.07049
    assert d["bounded"]["available_max_one_minus_inverse_z"] < 0.0012
    assert abs(d["synthetic_flat"]["audit"]["excluded_margin"]) < 1e-13
    ex = d["synthetic_loaded"]
    ds = ex["audit"]["distance_ratios"]
    assert ex["audit"]["excluded_margin"] < 0
    np.testing.assert_allclose(ds["16-12"][0] / ds["12-16"][0], ex["z"])


def test_sharp_inputs_and_replaced_middle():
    word = np.array([1, 2, 3])
    rho = r.a.project(np.eye(27)[r.a.WORDS.index(tuple(word))])
    x = r.reset(rho, 1, r.v.MIXED)
    target = sum(
        r.a.project(np.eye(27)[r.a.WORDS.index((1, i, 3))]) / 3 for i in (1, 2, 3)
    )
    np.testing.assert_allclose(x, target, atol=1e-15)
    # Verify the short links even on a polarized product and after the first gate.
    for trial in (rho, x):
        np.testing.assert_allclose(
            list(r.neighbours(trial, r.a.layer_matrices()).values()),
            0.5,
            atol=1e-14,
            rtol=0,
        )


def test_signed_pressure_is_material():
    # Constant lapse with y<1 (negative radial contraction) is a geometric
    # counterexample when the sign restriction is dropped. Smooth inner join
    # possible by supporting 1/y-1 strictly between the stations.
    a = 0.42
    k = 0.932
    y = (k - a) / (1 - a)
    assert (1 - 1 / y**2) < 0
    assert abs((k - a) / y - (1 - a)) < 1e-14
    assert 1 / k > 1
