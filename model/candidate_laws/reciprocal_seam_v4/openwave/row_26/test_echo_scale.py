"""Check the threshold from raw arms and the endpoints without floating point."""

from fractions import Fraction as F
import json
from math import ceil, exp, log
import pytest

from . import echo_scale as e


def test_raw_echo_bins_and_threshold():
    raw = json.loads(e.INPUT.read_text())
    for row in raw["cases"]:
        for send, key in enumerate(["first", "second"]):
            for i in range(5):
                x = row["raw_127"][6 * send + i]
                response = (
                    sum(
                        t * s[send] * (2 * s[-1] - 1)
                        for t, s in zip(x, raw["signs_and_mirror"], strict=True)
                    )
                    / 0.4
                )
                assert abs(response - row[key][i]) < 1e-12
    assert e.arrivals(raw) == [[2, 2], [4, 4], [4, 5]]
    with pytest.raises(ValueError):
        e.arrivals(raw, error=5e-5)


def test_stationary_endpoints():
    data = json.loads(e.OUT.read_text())
    gap = data["launches"][1]
    for row in data["bounds"]:
        name = row["case"]
        assert row["upper_numerator"] - row["lower_numerator"] == 1
        for side in ("lower_numerator", "upper_numerator"):
            z = 1 + F(row[side], row["denominator"])
            # Direct ratio of extreme allowed optical intervals, with no
            # cancellation of powers against the comparison polynomial.
            if name == "difference":
                ratio = (1 / z - 1 / z**4) / (1 / z**2 - 1 / z**3)
            else:
                duration = 4 if name == "prompt" else 2
                ratio = (1 - 1 / z**duration) / (1 - 1 / z ** (duration - 1))
            assert (z**gap < ratio) == (side == "lower_numerator")
        check = e.bound(gap, name)
        assert check["upper_numerator"] == row["upper_numerator"]
        assert abs(check["period_ratio"] - row["period_ratio"]) < 2e-13


def test_two_possible_rates_and_one_failed_prediction():
    data = json.loads(e.OUT.read_text())
    for row in data["controls"]:
        h = log(row["period_ratio"]) / 4096
        for a, b in zip(row["first"], row["second"], strict=True):
            assert (
                abs(1 - exp(-h * a) - (exp(-4096 * h) - exp(-h * (4096 + b)))) < 3e-15
            )
        bins = list(map(ceil, row["second"]))
        assert bins == ([2, 4] if row["period_ratio"] < 1.3 else [3, 5])
