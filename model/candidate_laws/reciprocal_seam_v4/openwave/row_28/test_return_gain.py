"""Cross-check the finite response against exact paths, frequencies and operator controls."""

from fractions import Fraction as F
import json
import numpy as np
import pytest
from . import return_gain as a, test_return_axes as z


def test_exact_horizons():
    table = z.axes()

    def support(n):
        return {tuple(int(64 * t) for t in v) for h, v in table.items() if len(h) <= n}

    assert support(2) == set(a.EARLY[:2])
    assert support(3) == set(a.EARLY) | {(-24, 12, -44)}
    assert set(a.LATE) <= support(4)
    # Through three sweeps the only zero-x axes cannot cancel in the yz plane.
    assert max(v[0] for v in support(3)) == 0
    assert {v for v in support(3) if not v[0]} == {(0, 0, 64), (0, -32, -32)}
    for axes, weights, den in ((a.EARLY, [2, -2, 5, 4], 9), (a.LATE, [5, 6, 3, 4], 18)):
        assert sum(weights) == den
        for d in range(3):
            assert (
                sum(F(w, den) * v[d] for w, v in zip(weights, axes, strict=True)) == 0
            )


@pytest.fixture(scope="module")
def key():
    return a.r.v.find(a.r.md.GROUP)[0]


def test_full_dynamics_by_history(key):
    exact = z.axes()
    for field in a.r.v.FIELDS:
        measured = a.flight(key, field)
        assert set(measured) == set(exact)
        for h, (axis, p, x) in measured.items():
            assert p > 0 and abs(x.trace() - p) < 1e-12
            assert tuple(F(v, 64) for v in axis) == exact[h]
        # Check all monitored returns against a separate recursion with no path expansion.
        u, lo, v, _ = a.rf.apparatus(key, field)
        for rho in (a.r.ARMS["phase"], a.r.ARMS["centre"], a.r.ARMS["twinB"]):
            output = a.rf.returns(u, lo, v, "full", rho, steps=4)
            for i, block in enumerate(output, 1):
                expected = sum(
                    np.trace(odd @ rho).real
                    for h, (_, _, odd) in measured.items()
                    if len(h) == i
                )
                assert abs(a.r.Q[:, 0] @ block @ a.r.Q[:, 0] - expected) < 1e-12


def test_report_and_readings():
    data = json.loads(a.OUT.read_bytes())
    fresh = json.loads(json.dumps(a.report()))
    for field, saved in data["fields"].items():
        obs = fresh["fields"][field]
        for k in (
            "early_rates",
            "late_rates",
            "binary_score",
            "raw_conditional_odd_extrema",
            "coordinate_error_bound",
            "conditional_metric",
            "conditional_slope",
        ):
            np.testing.assert_allclose(obs[k], saved[k], rtol=0, atol=1e-9)
        assert obs["returns_by_sweep"] == saved["returns_by_sweep"]
        assert obs["independent_pairs"] == saved["independent_pairs"] == 21
        assert max(obs["binary_score"]) < 0.95
        assert obs["independent_field_covariance"] is None
        assert max(obs["coordinate_error_bound"]) < 0.004
        assert obs["raw_conditional_odd_extrema"][1] > 0.86
        assert abs(obs["centred_action_scales"]["D"] - np.pi / 8) < 1e-9
        assert obs["conditional_slope"] == [2.0, 0.0, 0.0, 0.0]
        assert obs["conditional_metric"] == [-4, 4, 4, 4]
        for label, record in saved["launch_comparisons"].items():
            live = obs["launch_comparisons"][label]
            for axes, stop in ((a.EARLY, "early"), (a.LATE, "late")):
                rates = saved[stop + "_rates"]
                odds = record[stop + "_joint_odd"]
                np.testing.assert_allclose(
                    odds, live[stop + "_joint_odd"], rtol=0, atol=1e-10
                )
                x = a.invert(axes, np.column_stack((rates, odds)))
                np.testing.assert_allclose(x, record["coordinates"], rtol=0, atol=2e-8)
            assert abs(x[0] - record["centred"]) < 1e-8
        readings = obs["launch_comparisons"]
        assert readings["uniform"]["centred"] == 0
        assert readings["twinA"]["centred"] == readings["twinB"]["centred"] == 1
        assert (
            readings["twinA"]["coordinates"][2]
            > 0
            > readings["twinB"]["coordinates"][2]
        )


def test_centred_forecast_from_history_detector(key):
    from . import field_contrast as c

    for f in a.r.v.FIELDS:
        groups = a.compress(a.flight(key, f), 4)
        coefficients = np.array([5, 6, 3, 4]) / 18

        def gain(x):
            rates, odd = a.read(groups, a.LATE, a.t.prepare(x)).T
            return 2 * coefficients @ (odd / rates)

        anchor = a.t.ANCHOR

        def predicted(t):
            y = anchor + t * c.DIRECTION
            return gain(anchor) * gain(y) / a.t.ap.square(y - anchor)

        pairs = [[predicted(s), predicted(-s)] for s in c.STEPS]
        contrast = c.compare(pairs)
        assert abs(contrast["inferred_slope"] - 2) < 1e-10
        assert abs(contrast["held_odd_miss"]) < 1e-9
        assert abs(predicted(0.025) + 560) < 1e-8
        # The raw gain itself still fails the proposed field contrast.
        raw = c.compare(
            [
                [gain(anchor + s * c.DIRECTION), gain(anchor - s * c.DIRECTION)]
                for s in c.STEPS
            ]
        )
        assert raw["inferred_slope"] is None
        assert abs(raw["held_odd_miss"] + 0.3) < 1e-10


def test_directional_blindness_when_flags_are_hidden(key):
    for field in a.r.v.FIELDS:
        all4 = a.compress(a.flight(key, field), 4)
        aggregate = sum(w for _, w in all4.values())
        eig, vec = np.linalg.eigh(a.r.Q.T @ aggregate @ a.r.Q)
        # Scale one preparation so the unlabelled odd probabilities agree exactly.
        m = eig[0] / eig[1]
        low = a.r.pure(a.r.Q @ vec[:, 0])
        high = m * a.r.pure(a.r.Q @ vec[:, 1]) + (1 - m) * a.r.pure(a.r.S)
        assert abs(np.trace(aggregate @ (low - high))) < 1e-12
        assert m < 0.17
        assert abs(a.invert(a.LATE, a.read(all4, a.LATE, high))[0] - m) < 1e-11
