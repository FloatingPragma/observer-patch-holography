"""The decoder sees two orderings and has no argument for geometric time."""

import json
import sys
from math import atanh, pi
from pathlib import Path

import mpmath as mp
import numpy as np
import pytest
from scipy.linalg import eigh

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
import diamond_clock as dc


def test_inversion_and_missing_order():
    measured = dc.report()
    prior = json.loads((ROOT / "receipts" / "diamond_clock.json").read_text())
    assert measured["example_inversion_error_bound"] < 0.000513
    for a, b in zip(measured["checks"], prior["checks"], strict=True):
        for key in a:
            assert np.array(a[key]) == pytest.approx(
                np.array(b[key]), rel=1e-9, abs=1e-12
            )
        assert a["inverse_branch_derivative_floor"] > 0.232
        assert a["incorrect_order_imaginary"] == 0.0
    last = measured["checks"][-1]
    assert last["geometric_error"] < 0.000915 < last["constant_rate_error"]
    assert last["agreement_error"] < 0.000053
    assert last["weight_above_frequency_20"] < 4.86e-5
    assert last["smallest_generalized_eigenvalue"] < 1e-20


def test_direction_and_gram_ratio():
    with mp.workdps(40):
        g = dc.gram(6)
        spec = dc.modular_spectrum(g)
        reverse = dc.modular_spectrum(g.T)
    # For real probes, reversing both orders conjugates the pencil and
    # the metric together. A diagonal autocorrelation is blind to this.
    g = np.array(g.tolist(), complex)

    def direct(metric, s):
        d, v = eigh(metric.T, metric)
        w = metric @ v
        return (w * np.exp(-1j * s * np.log(d))) @ w.conj().T

    for s in [0.01, 0.13, 0.17]:
        a = direct(g, s)
        b = direct(g.T, s)
        assert a[0, 0] == pytest.approx(dc.signal(spec, s), abs=1e-9)
        assert dc.signal(reverse, s) == pytest.approx(dc.signal(spec, s), abs=1e-12)
        assert dc.signal(reverse, s) == pytest.approx(b[0, 0], abs=1e-9)
        assert dc.elapsed(spec, dc.signal(spec, s)) == pytest.approx(s, abs=1e-11)
    # The imaginary part of the ordered unequal-probe reading fixes
    # the missing orientation at a common calibration write.
    assert g[0, 1].imag > 0.6 and g.T[0, 1].imag < -0.6
    assert abs(direct(g, 0.01)[0, 1] - direct(g.T, 0.01)[0, 1]) > 1


def test_radii_origins_and_translation():
    t = [-0.25, 0, 0.25, 0.5]
    a = [atanh(x) / pi + 0.3 for x in t]
    b = [atanh(x / 2) / pi - 0.16 for x in t]
    assert dc.held_out(a, b[:-1]) == pytest.approx(b[3], abs=1e-14)

    # Combine two modular motions and recover a translation on a null coordinate.
    def flow(x, r, s):
        return r * np.tanh(atanh(x / r) + pi * s)

    def propagate(x, n, both=True):
        ds = 0.4 / (pi * 3 * n)
        for _ in range(n):
            x = flow(x, 2, 2 * ds)
            if both:
                x = flow(x, 1, -ds)
        return x

    assert abs(propagate(0.1, 1000) - 0.5) < 0.00003
    assert abs(propagate(0.1, 1000, False) - 0.5) > 0.05


def test_clipping_and_noise():
    # The perturbation is specified in the calibrated symmetric basis.
    n = 32
    with mp.workdps(55):
        g = dc.gram(n)
        spec = dc.modular_spectrum(g)
        inv = mp.cholesky((g + g.T) / 2) ** -1
        matrix = np.array((inv * ((g - g.T) / 2) * inv.T).tolist(), complex)
    noise = np.random.default_rng(184).normal(size=(n, n))
    delta = 1j * (noise - noise.T)
    delta *= 1e-13 / np.linalg.norm(delta)
    probe = np.eye(n)[0]
    for s in [-0.21, 0.04, 0.19, 0.24]:
        signal = dc.clipped_signal(matrix + delta, probe, s, 20)
        assert abs(signal - dc.signal(spec, s)) <= 0.232 * dc.time_error(
            20, 4.86e-5, 0.24, 0.232, 1e-13, 0, 0
        )
    with pytest.raises(ValueError):
        dc.time_error(20, 0, 0.24, 0, 0, 0, 0)
