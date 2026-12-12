"""Cross-check the conditional source prices without reading any fitted scale."""

import json
from fractions import Fraction as F
from math import fsum, isclose, log, sqrt

from scipy.integrate import quad

from model.candidate_laws.reciprocal_seam.openwave.experiments.enclosing_survey import (
    prices,
)


def test_acceptance_cost():
    accepted = prices.trials()
    for q in (F(1, 7), F(1, 5), F(3, 8), F(1, 20)):
        weights = [q if b == 0 else (1 - q) / 6 for _, b, _ in accepted]
        p = [v / sum(weights) for v in weights]
        x = sum(v for v, (k, _, _) in zip(p, accepted, strict=True) if k == 0)
        assert x == q / (2 + q)
        assert (
            sum(v for v, (_, b, _) in zip(p, accepted, strict=True) if b == 0) == 3 * x
        )
        kl = fsum(float(v) * log(105 * v) for v in p)
        bound = 3 * x * log(15 * x) + (1 - 3 * x) * log(5 * (1 - 3 * x) / 4)
        assert abs(kl - bound) < 2e-14


def test_actual_stock_tilt():
    data = json.loads(prices.SOURCE.read_text())["panels"][0]["stock_transfer"]
    words = prices.trials()
    for r in data["runs"]:
        sign = r["sign"]
        counts = [
            (202 + sign * data["B"][b]) * (202 + sign * data["C"][c])
            for _, b, c in words
        ]
        conditional = sum(
            prices.price(*word) * count
            for word, count in zip(words, counts, strict=True)
        ) / sum(counts)
        assert conditional == F(r["regional_energy"])
    assert prices.rates()["energy_calibrated"] == F(1404928, 724967325)


def test_variance_from_exact_curve():
    # D(3x || .2) as a second-order integral, avoiding log cancellation.
    for delta in [1e-7, -1e-7]:
        d = quad(
            lambda t: 9 * (1 - t) / ((0.2 + 3 * t * delta) * (0.8 - 3 * t * delta)),
            0,
            1,
        )[0]
        assert abs(1 / (2 * d) - float(prices.rates()["inputs"])) < 1e-8


def test_catalogue_predictions():
    archive = json.loads((prices.HERE / "prices.json").read_text())
    g, o, names, groups, counts = prices.sparc()
    assert sum(counts) == 960 and len(names) == 115
    for name, mode in [
        ("inputs", "cold"),
        ("mask", "paired"),
        ("energy_calibrated", "cold"),
    ]:
        result = archive["comparisons"][name][mode]
        a = result["orbit_scale"]
        residual = []
        for k, galaxy in enumerate(names):
            e = [
                log(obs / (bar + sqrt(a * bar)), 10)
                for obs, bar in zip(o[groups == k], g[groups == k], strict=True)
            ]
            mean = fsum(z * z for z in e) / len(e)
            residual.append(mean)
            assert isclose(
                sqrt(mean), result["deep"]["by_galaxy"][galaxy][2], rel_tol=1e-7
            )
        assert isclose(
            sqrt(fsum(residual) / len(names)), result["deep"]["rms_dex"], rel_tol=1e-8
        )
        if name != "energy_calibrated":
            assert len(result["diffuse_limit"]) == 6
            assert all(
                r["low_mass_limit"] > r["reported_range_kms"][1]
                for r in result["diffuse_limit"].values()
            )
