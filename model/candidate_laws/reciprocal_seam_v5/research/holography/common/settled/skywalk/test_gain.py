"""Independent finite checks of the constrained response and stopping cost."""

import json
from fractions import Fraction as F
from math import comb, log, pi

import numpy as np

from model.candidate_laws.reciprocal_seam_v5.research.holography.common.settled.skywalk import (
    gain as g,
)


def test_verified_records():
    data = g.kernel.stable(g.run())
    assert data == json.loads((g.HERE / "gain.json").read_text())
    for test in data["calibration"]:
        sample = test["readings"][1]
        lo, hi = sample["bracket"]
        assert lo < 16 / pi < hi and sample["floating_susceptibility"] < lo
        assert abs(sample["gates"]["4"]["mean_offers"] - 32) < 0.025
        assert abs(test["log_change"] - 2 * log(9 / 7)) < 0.002
        for result in test["comparisons"].values():
            assert abs(result["predicted_contrast"] - result["length_contrast"]) < 0.005
        for index in (0, 2):
            row = test["readings"][index]
            assert abs(row["presence"] - row["floating_prediction"]) > 0.028
    cnt = data["control"]["incidence"]
    act = data["control"]["action"]
    assert abs(act["action_change"] - cnt["action_change"]) > 0.005
    assert abs(act["log_length"] - cnt["log_length"]) > 0.03


def test_nonparametric_score():
    # n steps contain the same information as the signed active-minus-even count.
    for n in range(1, 53):
        variance = F(0)
        upper = F(0)
        for j in range(2 * n + 1):
            prob = F(comb(2 * n, j), 4**n)
            variance += prob * (j - n) ** 2
            upper += prob * abs(j - n)
        assert variance == F(n, 2)
        assert upper == g.fixed_limit(n)
    assert g.fixed_limit(50) < 4 < g.fixed_limit(51)


def test_stopping_and_price():
    for d in range(1, 8):
        q, t = g.exit_law(d, 0.5)
        g.eq([q, t], [0.5, 2 * d * d])
        for p in (0.3, 0.45, 0.625):
            q, t = g.exit_law(d, p)
            g.eq(t, g.exit_law(d, 1 - p)[1])
            g.eq(q / (1 - q), (p / (1 - p)) ** d)
            g.eq(d * (2 * q - 1), t * (2 * p - 1) / 2)
    # Independent projection of the bank price off absence and normalization.
    y = np.array([pi / 2, pi / 2, 0.0, 0.0])
    o = np.array([1, 1, 1, 0.0])
    weights = np.array([0.125, 0.125, 0.25, 0.5])
    projected = y - (pi / 4) * o
    g.eq(weights @ projected, 0)
    g.eq(weights @ (projected * o), 0)
    g.eq((pi / 2) / (weights @ projected**2), 16 / pi)


def test_signed_length_identity():
    for p in (0.38, 0.45, 0.5, 0.5625, 0.625):
        t = log(p / (1 - p))
        for d in (1, 3, 4, 5):
            q, _ = g.exit_law(d, p)
            for gate in (0.5, 1 / np.sqrt(2), 1):
                a = gate * q + (1 - gate) / 2
                g.eq(0.5 * log(a / (1 - a)), np.arctanh(gate * np.tanh(d * t / 2)))
                if gate == 1 and d == 4:
                    g.eq(0.5 * log(a / (1 - a)), 2 * t)
