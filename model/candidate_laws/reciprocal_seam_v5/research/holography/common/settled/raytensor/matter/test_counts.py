"""Hold out pilot 55 and check both the failure and the angular source decoder."""

from math import exp, pi

import numpy as np

from . import counts as c


def test_earlier_counts_and_failure_controls():
    table = c.recount()
    v = np.vstack([0.8 * np.eye(3), c.d.V])
    z = v @ np.array([0.6, 0.8, 0])
    s = np.sqrt(1 - (v * v).sum(axis=1))
    ideal = 2 * np.arctanh((1 / 6 - z**2) / (14 * 36))
    for key in ("sharp", "reverse", "shuffle"):
        row = table[key]
        truth = ideal if key != "shuffle" else np.zeros(4)
        bounds = row["four"]
        assert ((bounds[:, 0] < truth) & (bounds[:, 2] > truth)).all()
        for method in ("exact", "measured", "blank"):
            low, _, high = row[method]["residual"]
            if key == "shuffle":
                assert low < 0 < high
            elif method == "blank":
                assert high < -8e-5
            else:
                assert low > 8e-5
    # Independent compatible four-volume law, with arbitrary global log ratio.
    source = np.array([[0.6, 0], [0.8, 0], [0.0, 0]])
    x = 1 / (189 * pi)
    expected = -2 * x * s * z**2
    for b in [-0.03, 0.01, 0.09]:
        result = c.linear_test(np.repeat((b + expected)[:, None], 3, axis=1), source)
        assert max(abs(result["residual"])) < 1e-15
    assert 54 * exp(-31) < 2e-12


def test_nonlinear_conversion_estimates_the_source_not_a_raw_density():
    ray = c.recount()["sharp"]
    log = ray["four"][3]
    x = 1 / (189 * pi)
    expected = -2 * x * c.d.S * (49 / 80) ** 2
    corrected = -2 * x * c.d.S * (1 / 6 - 14 * 36 * np.tanh(log / 2))
    assert corrected[0] < expected < corrected[2]
    # The accidental agreement at one point does not persist at Z.
    assert log[0] < expected < log[2]
    assert ray["four"][2, 0] > 0
    print(corrected)
