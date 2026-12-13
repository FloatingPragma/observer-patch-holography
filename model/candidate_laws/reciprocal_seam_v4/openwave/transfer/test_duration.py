"""Check clock eliminations against the exact mode identities and negative controls."""

from copy import deepcopy
from pathlib import Path
import json
import math

import pytest

from . import action, duration as d
from ...runner import check


def test_raw_detector_and_independent_formula():
    saved = json.loads(Path(d.__file__).with_suffix(".json").read_bytes())
    check(d.read(), saved)
    for entry in saved["ratios"]:
        split = entry["split"]
        values = [
            (
                action.difference(action.momentum, split, v),
                action.difference(action.lagrangian, split, v),
            )
            for v in (0.4, 0.5)
        ]
        result = d.ratio(*values)
        assert entry["numerical"][0] < result < entry["numerical"][1]
        assert (
            abs(
                d.ratio(
                    *[
                        (p + 2, value + 1 + 2 * v)
                        for (p, value), v in zip(values, (0.4, 0.5), strict=True)
                    ]
                )
                - result
            )
            < 1e-13
        )


def test_one_clock_even_with_offsets_and_nonadditive_masses():
    # A smooth nonlinear duration, arbitrary masses, endpoint and rate phases.
    def coefficients(v, a, b, m):
        s = math.sqrt(1 - v * v / 3)
        return b + m * v / (3 * s), a + b * v - m * s

    values = [
        d.ratio(*[coefficients(v, *args) for v in (0.4, 0.5)])
        for args in ((0.4, -0.13, 2), (-0.1, 0.27, 7))
    ]
    assert abs(values[0] - values[1]) < 1e-13
    with pytest.raises(ValueError):
        d.ratio((1, 2), (1, 3))


def test_instrument_sensitivity_and_coarser_resolution():
    data = json.loads(d.SOURCE.read_bytes())
    # Remove all already-decoded summaries. Only binary banks and launch norms enter.
    stripped = deepcopy(data)
    for run in stripped["runs"]:
        for r in run["records"]:
            for key in list(r):
                if key not in {"split", "probabilities", "weights"}:
                    del r[key]
    a, b = d.infer(stripped).values()
    assert b > a
    a, b = d.infer(stripped, "8e-11").values()
    assert float(a.b) > float(b.a)
    stripped["runs"][0]["records"][0]["probabilities"][1][1] += 1e-7
    with pytest.raises(ValueError, match="quadratures"):
        d.infer(stripped)
