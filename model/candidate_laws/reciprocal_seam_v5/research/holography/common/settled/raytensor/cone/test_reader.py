"""Recount the unconditioned journal and compare with disjoint source banks."""

import json
from fractions import Fraction as F
from math import exp

import numpy as np

from . import comparison as c
from . import reader as r


def test_virtual_journals():
    data = json.loads((r.ROOT / "marks.json").read_text())
    r.experiment.replay(r.run(), data)

    def verify(tape):
        stops = np.asarray(tape["stops"])
        assert (stops >= 0).all() and stops.sum() == r.N
        assert stops[:, 0].sum() == tape["hits"]
        assert (np.arange(1, len(stops) + 1) @ stops.sum(axis=1)) == tape["pairs"]
        # The raw count rate and the endpoint estimator target the same rate.
        assert abs(tape["hits"] / r.N - r.N / tape["pairs"]) < 6e-7

    for row in data["reference"]:
        verify(row)
    for mode in r.MODES:
        for sign in ("plus", "minus"):
            for group in data[mode][sign]:
                verify(group["clock"])
                assert 0 < group["open_clock_bank"] < r.N
                assert all(0 < m < r.N for m in group["open_by_axis"])
                assert group["misses"] > 0
    assert 2 * (5 + 3 * 2 * 5 * 8) * exp(-r.X) < 7e-12


def test_held_clock_responses():
    data = json.loads((r.ROOT / "bounds.json").read_text())
    r.experiment.replay(c.calculate(), data)
    for mode in r.MODES:
        bank = data[mode]
        lo, _, hi, count = np.array(bank["estimates"]).T
        model = np.array(bank["exact_secant_at_measured_clock"]).T
        assert ((lo < model) & (model < hi)).all()
        assert ((lo < count) & (count < hi)).all()
        if mode == "ray":
            analytic = np.array(
                [
                    [
                        float(c.coefficient(x, s, l))
                        for x, s in zip(r.R[1:], r.C[1:], strict=True)
                    ]
                    for l in (0, 1)
                ]
            )
            assert ((lo < analytic) & (analytic < hi)).all()
            assert np.max(abs(analytic - model)) < 2e-6
            error = np.array(bank["residuals"])
            assert error[1, 0, 2] < 0 < error[1, 1, 0]
        else:
            assert ((lo < 0) & (hi > 0)).all()
        if mode != "shuffle":
            target, err = np.array(bank["central_and_shell_predictions"]).T
            assert (target - err > 0).all()
            assert ((target[4] - err[4]) > hi[:, 3]).all()
            if mode == "mixture":
                assert ((target[1:] - err[1:]) > hi).all()


def test_no_shared_rescaling_or_rate_exponent():
    data = c.fixed_weights()
    for a in range(1, 5):
        assert r.R[a] ** 2 + r.C[a] ** 2 == 1
    values = list(map(F, data["required_exponents"]))
    assert 0 < values[0] < values[1] < 1
    a, b = [list(map(F, row)) for row in data["two_residuals"]]
    assert a[0] * b[1] - a[1] * b[0] != 0


def test_trace_reversal_and_tenth_direction():
    frames = [np.asarray(f.normal, float) for f in r.panel.settings()]
    eta = np.diag([-1, 1, 1, 1])
    rng = np.random.default_rng(107)
    for _ in range(12):
        a = rng.normal(size=(4, 4))
        source = a + a.T
        reverse = source - eta * np.trace(eta @ source) / 2
        measured = np.array([v @ source @ v for v in frames[:7]])
        assert abs(c.PRESSURE @ measured - reverse[0, 0]) < 3e-14
        # Use the same ten normal readings as the finite OPH tensor proof.
        x = np.array([v @ reverse @ v for v in frames])
        decoder, held = r.panel.decoder()
        assert abs(held @ (decoder @ x[:10]) - x[10]) < 2e-13


def test_anonymous_gate_and_hidden_mixture():
    banks = list(r.kernels())
    for mode in ("mixture", "shuffle"):
        assert np.array_equal(r.contrasts(mode, banks), np.zeros((5, 6)))
    ray = np.array(r.contrasts("ray", banks))
    for row, z in zip(ray, r.R, strict=True):
        target = (1 / 6 - (float(z) * r.SIX @ np.array([0.6, 0.8, 0])) ** 2) / (18 * 28)
        np.testing.assert_allclose(row, target, rtol=0, atol=6e-15)
