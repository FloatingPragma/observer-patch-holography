"""Forward DL detector, cross-survey prediction, signed slope and operational control."""

from fractions import Fraction as F
import json
from math import log, pi

import numpy as np
import pytest

from . import contact_transfer as tr


def test_two_guides_and_three_work_predictions():
    result = tr.report()
    ref = json.loads(tr.OUT.read_text())
    for k, v in result.items():
        if k in ("source", "optical_ratios"):
            assert ref[k] == v
        else:
            np.testing.assert_allclose(v, ref[k], atol=1e-12, rtol=0)
    data = json.loads(tr.INPUT.read_text())
    for i, c in enumerate(data["trials"]):
        observed = tr.replay(data, c)
        np.testing.assert_allclose(
            observed, [c["hop"], c["odd"], c["stay_at_return"]], atol=1e-12, rtol=0
        )
        np.testing.assert_allclose(
            tr.replay(data, c, balance_centre=True), observed, atol=1e-12, rtol=0
        )
        if i >= 2:
            np.testing.assert_allclose(
                observed, result["leaf_predictions"][i - 2], atol=1e-12, rtol=0
            )
    assert abs(result["exchange"] - pi / 4) < 1e-12
    assert abs(result["work_unit"] - 1 / 27) < 1e-12
    work = json.loads(tr.fr.OUT.read_text())["cases"]
    for i, case in enumerate(work):
        np.testing.assert_allclose(
            case["early"][0][:2], result["early_BK"][i], atol=1e-12, rtol=0
        )
        signed = float(F(case["work"]))
        p, o = case["early"][0][:2]
        assert abs(tr.read(p, o)[0] * result["exchange"] - signed) < 1e-12
        raw, exchange = result["raw_and_corrected_BK_over_DL"][i]
        assert abs(exchange - 1) < 1e-12
        if i != 1:
            assert raw > 1.0011


def test_entropy_held_and_fixed_probe_control():
    result = tr.report()
    work = json.loads(tr.fr.OUT.read_text())["cases"]

    def entropy(x):
        p = sum(f * c["early"][0][1] for f, c in zip((1 - x, 0, x), work, strict=True))
        return -p * log(p) - (1 - p) * log(1 - p)

    eps = 1e-4
    for x, label in [(0.25, "entropy_per_plus"), (0.75, "reversed_reference")]:
        assert (
            abs((entropy(x + eps) - entropy(x - eps)) / (2 * eps) - result[label])
            < 1e-10
        )
    assert result["entropy_per_plus"] > 0.0022
    assert result["reversed_reference"] < -0.0022
    assert entropy(0.25) == pytest.approx(entropy(0.75), abs=1e-13, rel=0)
    # Recompute the absolute background and relative signal for every matched pilot.
    for dart in tr.return_pilot.DARTS:
        replies = []
        for t in (-1, 0, 1):
            p, e, taps = tr.return_pilot.prepare(t)
            trial = tr.return_pilot.route(p, e, taps, dart, t)
            replies.append(trial["records"])
        for tap in ("P", "Q"):
            for key in ("pilot", "even_energy"):
                assert len({tuple(r[tap][key]) for r in replies}) == 1
            assert len({tuple(r[tap]["blank_third"]) for r in replies}) == 3
