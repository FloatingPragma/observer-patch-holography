"""Check the pooled Q comparison and the matched AB inputs on the registered rule."""

import json
from fractions import Fraction as F
from math import pi

import numpy as np

from ...dynamics import Sector
from ..row_26 import q_release as q
from . import q_flip as flip


def test_exact_loss_contrasts():
    data = flip.report()
    assert json.loads(flip.OUT.read_text()) == json.loads(json.dumps(data, default=str))
    rows = data["inputs"]
    assert [rows[w]["two_visits"] for w in q.NAMES] == ["BD", "BC", "AD", "AC"]
    for left, right in [("AD", "AC"), ("BD", "BC")]:
        for key in ("labels", "incident"):
            assert rows[left][key] == rows[right][key]
    for side in [0, 1]:
        gap = (
            rows["AC"]["principal_loss"][side] - rows["AD"]["principal_loss"][1 - side]
        )
        assert gap == data["AC_minus_AD_principal_loss"][side]
        assert gap / 2 == data["pooled_principal_loss_difference"][side]
    lo, hi = data["pooled_principal_loss_difference"]
    assert F("0.00158863") < lo <= hi < F("0.00158868")
    assert data["sharp_max_error_lower_AB_only"] == lo
    bound = data["residual_contrast_lower_at_99pct_odd_error_1e_4"]
    worst = (
        F(99, 100) * rows["AC"]["principal_loss"][0] - rows["AD"]["principal_loss"][1]
    )
    assert F(".00250") < bound < float(worst) - 2 * pi * 1e-4


def test_two_uninterrupted_visits_and_readout_control():
    _, _, panel, ids = q.apparatus()
    edge = panel.edges[1]
    for i in ids:
        stock = dict(zip(panel.owners, panel.words[i], strict=True))
        ab = Sector([edge], {v: stock[v] for v in edge}, [panel.fluxes[i][1]])
        for n, hop in enumerate([0, 0.5, 1]):
            v = ab.evolve(n)
            meter = ab.work(v, [0])
            assert abs(abs(v[1]) ** 2 - hop) < 1e-14
            assert abs(meter["field"] - 4 / 18) < 1e-14
            assert abs(meter["exchange"] - 6 * pi / 4) < 1e-14
        # Recording the intermediate orientation destroys the certain transfer.
        half = abs(ab.evolve(1)) ** 2
        assert (
            abs(
                sum(
                    p * abs(ab.evolve(1, u)[1]) ** 2
                    for p, u in zip(half, np.eye(2), strict=True)
                )
                - 0.5
            )
            < 1e-14
        )
    for sign in [-1, 1]:
        rates = np.array(q.rates(panel, ids, sign * pi / 12))
        high = 0.5 + sign * 0.25
        assert abs(rates[1:3].sum() - high) < 1e-14
        moved = rates[[2, 3, 0, 1]]
        assert abs(moved[1:3].sum() - (1 - high)) < 1e-14
        np.testing.assert_allclose((rates + moved) / 2, 0.25, atol=1e-14, rtol=0)
