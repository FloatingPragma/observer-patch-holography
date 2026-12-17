"""Independent extraction, calibration, angle and projection tests."""

import json
from fractions import Fraction as F
from math import exp

import numpy as np

from ..sky import sky
from . import chord as c
from . import held, views, window


def test_affine_and_skew_terms():
    # The double difference rejects all single-arm offsets and the skew part.
    rng = np.random.default_rng(231)
    a, b = rng.normal(size=(2, 3)) / 32
    h = rng.normal(size=(3, 3)) / 10
    poles = c.POLES
    z = 0.91 + (poles @ a)[:, None] + (poles @ b)[None, :] - poles @ h @ poles.T
    recovered = c.recover(c.GAIN * z)
    g = np.array(recovered["gram"])
    np.testing.assert_allclose(g, (h + h.T) / 2, atol=2e-15)
    np.testing.assert_allclose(
        recovered["largest_single_term"], np.max(abs(np.r_[a, b]))
    )
    delta = poles[:, None, :] - poles[None, :, :]
    direct = z + z.T - np.diag(z)[:, None] - np.diag(z)[None, :]
    np.testing.assert_allclose(
        direct, np.einsum("abi,ij,abj->ab", delta, g, delta), atol=2e-15
    )


def test_arbitrary_angle_effect_and_independent_projection():
    # This checks the continuous linear extension, not extra launch records.
    _, lines, _ = c.boosted.ordered(c.XY)
    a = c.boosted.EFF * (lines[1] + lines[2]) / float(c.MU)
    pauli = (sky.EYE, *sky.PAULI)
    s = np.array([[np.trace(a @ np.kron(u, v)).real / 4 for u in pauli] for v in pauli])
    np.testing.assert_allclose(s, np.diag([1, -1, -1, -1]), atol=1e-12)
    for r in c.RADII:
        setup = views.banks(c.XY, held.DEEP, r)
        for j, pole in enumerate(c.POLES):
            brightness = views.expose(setup, j // 2, (-1) ** j)[0]
            np.testing.assert_allclose(brightness, r * c.project() @ pole, atol=1e-13)


def test_counts():
    rec = json.loads((window.HERE / "chord.json").read_text())
    assert F(rec["mu"]) == F(49, 16384)
    n = rec["ready_per_pair"]
    assert (n - 1) * c.MU / 2 < (1 << 34) <= n * c.MU / 2
    error = rec["bounds"]["all_unit_tangents"]
    assert 864 * exp(-30) < 1e-10 and error < 0.000126
    assert rec["source"]["manifest"] == sky.registration()["manifest"]
    assert rec["source"]["extract"] == sky.registration()["extract"]
    for receipt in (rec, c.run()):
        for row in receipt["surveys"]:
            r = float(F(row["R"]))
            for key, x in (("plain", np.eye(3)), ("projected", c.project())):
                bank = row[key]
                counts = np.array(bank["records"])
                assert np.all(counts.sum(axis=1) == n) and np.min(counts) >= 0
                assert (
                    counts.sum() + sum(bank["setup_misses"])
                    == bank["offered_including_setup"]
                )
                y = counts[:, -3:-1].sum(axis=1).reshape(6, 6) / c.GAIN
                expected = r * r * x.T @ x
                diff = y - (1 - c.POLES @ expected @ c.POLES.T)
                assert abs(diff).max() < rec["bounds"]["odd_rate"]
                # All four Walsh terms of each pair of axes, with no fit.
                block = diff.reshape(3, 2, 3, 2)
                for p in ([1, 1], [1, -1]):
                    for q in ([1, 1], [1, -1]):
                        coef = np.einsum("i,aibj,j->ab", p, block, q) / 4
                        assert abs(coef).max() < rec["bounds"]["coefficient"]
                estimate = c.recover(counts[:, -3:-1].sum(axis=1))
                for label, value in estimate.items():
                    np.testing.assert_allclose(
                        bank["estimate"][label], value, rtol=1e-12, atol=1e-12
                    )
                g = np.array(bank["estimate"]["gram"])
                assert np.linalg.norm(g - expected, ord=2) < error
                assert (
                    np.linalg.norm(g - r * r * np.eye(3), ord=2) > 0.35
                    if key == "projected"
                    else np.linalg.norm(g - r * r * np.eye(3), ord=2) < error
                )
            for case in row["overlap"]:
                m = np.array(case["projected"]) - np.array(case["unprojected"])
                goal = np.diag([r * r * (9 / 7) ** 2 - case["y"], 0])
                assert np.linalg.norm(m - goal, ord=2) < 2 * error
                assert case["meridian_excess"] > 0.016
