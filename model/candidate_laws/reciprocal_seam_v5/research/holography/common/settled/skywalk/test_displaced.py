"""Checks of the held aperture, count-only reader, continuum trace and loss controls."""

import json
from math import pi, tan

import numpy as np

from model.candidate_laws.reciprocal_seam_v5.research.holography.common.settled.skywalk import (
    displaced as d,
)


def test_replay_and_null_controls():
    result = d.run()
    assert d.k.stable(result) == json.loads((d.k.HERE / "displaced.json").read_text())
    assert result["pointwise_quadrature_within_2e_11"]
    panels = result["panels"]
    for m in map(str, d.ORDERS):
        for key in ("rim", "bulk", "fixed_volume_contraction"):
            for label in ("", "_wide"):
                d.k.close(
                    panels["plus" + label]["orders"][m][key],
                    -panels["minus" + label]["orders"][m][key],
                )
            d.k.close(panels["both"]["orders"][m][key], 0)
    outer = panels["offset_outside"]["continuum"]
    assert outer["rim"] > 0.15 and outer["volume_adjustment"] > 0.15
    d.k.close(outer["fixed_volume_contraction"], 0)
    one = result["one_hop"]
    assert (
        one["panels"]["plus"]["contraction"]
        > one["panels"]["plus"]["contraction_radius_99_family"]
    )
    for name, item in one["panels"].items():
        ideal = panels[name]["orders"]["2"]["fixed_volume_contraction"]
        assert abs(item["contraction"] - ideal) < item["contraction_radius_99_family"]
    comparison = one["first_report_continuation"]["32"]["plus"]
    assert comparison["fixed_volume_contraction"] > 0.06
    assert abs(comparison["random_Z_control"]) < 0.01
    assert panels["plus"]["held_target"] > 2 * comparison["fixed_volume_contraction"]


def test_trace_bound_and_held_formula():
    for tick in range(-8, 9):
        t = tick * pi / 32
        for R in (pi / 11, pi / 8, pi / 6):
            terms = d.limiting_terms(t, R)
            d.k.close(d.budget(terms, R)["fixed_volume_contraction"], d.target(t, R))
            for m in (2, 6, 40, 510, 2048):
                n, g = d.spectrum(m)
                error = abs(d.integrate(n, g, t, R) - terms)
                assert np.all(error <= d.bounds(n, g, t, R) + 1e-12)
    d.k.close(d.target(d.POLE, pi / 8), tan(pi / 16) / np.sqrt(2))


def test_all_count_weights_without_a_source_model():
    rng = np.random.default_rng(179)
    for m in (2, 4, 6, 8, 16, 32, 64):
        n, _ = d.spectrum(m)
        for t, R in d.CASES.values():
            caps, w = d.cap_scores(m, t, R)
            assert len(caps) == m // 2 and (abs(caps - R) > 1e-8).all()
            coeff = rng.normal(size=len(n))

            def totals(s, coeff=coeff, n=n):
                return np.array(
                    [
                        np.sum(coeff * np.sin(s) * np.sin(n * s)),
                        np.sum(
                            coeff
                            * (
                                np.sin((n - 1) * s) / (n - 1)
                                - np.sin((n + 1) * s) / (n + 1)
                            )
                        )
                        / 2,
                    ]
                )

            d.k.close(w @ np.array([totals(s)[1] for s in caps]), totals(R))


def test_continuation_and_twirl():
    rng = np.random.default_rng(330)
    x = rng.normal(size=(128, 4))
    x /= np.linalg.norm(x, axis=1)[:, None]
    x[:, 0] = abs(x[:, 0])
    for m in (2, 4, 8, 16, 32):
        y = d.continuation(m, d.POLE, pi / 8, x)
        d.k.close(d.continuation(m, d.POLE, pi / 8, x * [1, -1, -1, 1]), -y)
        d.k.close(d.continuation(m, 0, pi / 8, x), 0)
