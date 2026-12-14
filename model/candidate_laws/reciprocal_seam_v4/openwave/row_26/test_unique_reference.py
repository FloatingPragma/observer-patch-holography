"""Check curvature, all population slopes and the restricted-tangent control."""

import json
from math import log

import numpy as np
from numpy.polynomial import Polynomial

from . import unique_reference as m
from ...runner import check


DATA = json.loads(m.OUT.read_bytes())


def test_global_bounds():
    check(m.run(), DATA)
    p = Polynomial([0, 1])
    assert 4 * (1 + 3 * p) ** 3 - 81 * p == (6 * p - 1) ** 2 * (3 * p + 4)
    assert (1 + 3 * p) ** 2 - 12 * p == (1 - 3 * p) ** 2
    for label, whole, pair, toward, change in [
        ("reciprocal", 0.628, 0.456, 0.0284, 0.419),
        ("product", 0.317, 0.230, 0.1376, 1.143),
    ]:
        d = DATA["tests"][label]
        assert d["whole_hessian_ratio_upper"] < whole
        assert d["pair_hessian_ratio_upper"] < pair
        assert d["whole_slope_lower"] > toward
        assert d["pair_derivative_lower"] > change


def test_actual_preparations_and_constrained_stationarity():
    c = m.patch_charge
    visits = c.a.layer_matrices()
    branches = list(c.d.branches(c.d.setup(visits)[0]))
    s, ref = c.prepare()
    p0 = ref @ c.SPECTRUM
    costs = np.repeat(c.SPECTRUM, c.RANKS)

    def table(weights):
        return np.repeat(weights / c.RANKS, c.RANKS)

    for label, d in DATA["tests"].items():
        power = 2 if label == "reciprocal" else 1

        def price_derivative(p):
            return -2 * s * ((1 + 3 * p0) / (1 + 3 * p)) ** power

        def gradient(w):
            return -1 - np.log(w) + price_derivative(w @ costs) * costs

        assert np.ptp(gradient(table(ref))) < 1e-12
        weights = np.array(d["constrained_control"])
        result = c.compare(weights, branches, visits)
        p = result["odd"]
        assert abs((1 + 3 * p) / 8 - d["proposed_contrast"]) < 1e-13
        assert (
            abs((4 * result["measured_end_match"] + 1 - 4 * p) / 3 - weights[0]) < 1e-13
        )
        w = table(weights)
        g = gradient(w)
        # Every variation preserving S, including redistributions within ranks.
        assert max(np.ptp(g[:10]), np.ptp(g[10:])) < 1e-12
        assert (table(ref) - w) @ g > d["whole_slope_lower"]
        assert (
            log((1 - p) / (2 * p)) + price_derivative(p) / 2
            > d["pair_derivative_lower"]
        )
        # Independent negative Hessian check on the full 25-dimensional tangent.
        hess = -np.diag(1 / w) - 3 * power * price_derivative(p) / (
            1 + 3 * p
        ) * np.outer(costs, costs)
        tangent = np.eye(26)[:25] - np.eye(26)[25]
        assert np.linalg.eigvalsh(tangent @ hess @ tangent.T)[-1] < 0
