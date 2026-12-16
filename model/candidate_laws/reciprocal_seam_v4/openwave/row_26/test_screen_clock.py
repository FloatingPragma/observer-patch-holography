"""Inversion, admissible responses and the exact remaining clock ambiguity."""

import json

from flint import acb, ctx
import numpy as np

from . import screen_clock as c


def product(u, v, h, width=1, gain=1):
    z = (width + 1j * h) ** 2
    return gain * np.sqrt((width**2 + u) / (z + u)) * np.sqrt((width**2 + v) / (z + v))


def test_disjoint_only_and_bounds():
    data = c.screen_inputs.read()
    train, held = c.raw(data)
    # Remove the reference self reading, both port tables and all unused digits.
    selected = set(train) | set(held)
    assert 0 not in selected
    for item in ("routes", "signs", "bank", "reverse_last"):
        del data[item]
    for i in range(len(data["ratios"])):
        if i not in selected:
            data["ratios"][i] = None
    bounds = c.calibrate(data, train, "1e-12")
    for field, goal, err in [
        ("first", 1, 7e-6),
        ("later", 2, 1.1e-4),
        ("square_scale", 1, 9e-5),
        ("time_per_length", 2, 2e-4),
        ("gain_first", 1, 5e-8),
        ("gain_later", 1, 3e-7),
    ]:
        assert abs(bounds[field] - goal) < err
    row = c.report()
    assert row["distinct_held"] == 2448
    assert row["max_complex_error"] < 6e-11
    assert row["three_max_error"] < 1e-9
    assert row["dilation_control_max"] > 0.08
    saved = json.loads(c.OUT.read_text())
    np.testing.assert_allclose(
        list(row["normalized"].values()),
        list(saved["normalized"].values()),
        rtol=0,
        atol=1e-12,
    )


def test_real_distances_are_possible():
    # Independent forward evaluation for the simple integer lag ratios.
    data = c.screen_inputs.read()
    train, held = c.raw(data)
    q = np.asarray(data["ratios"])[np.r_[train, held]] / data["digits"]
    z = q[:, ::2] + 1j * q[:, 1::2]
    r = z[:, 0] ** -2 - 1
    p = (-r.real - r.imag / 2) / 5
    s = r.imag / 2 + 2 * p
    gap = np.sqrt(np.maximum(0, s * s - 4 * p))
    u, v = 2 / (s + gap) - 1, 2 / (s - gap) - 1
    assert np.min(u) > 0
    for i in range(2):
        assert abs(product(u, v, i + 1) - z[:, i]).max() < 2e-13


def test_simultaneous_drift_and_hidden_rescaling():
    u = np.array([0.25, 0.5, 0.125, 2.0, 1.5])
    v = np.array([1.0, 0.75, 0.25, 3.0, 0.5])
    first = product(u, v, 0.8, gain=1.2)
    later = product(u * 1.21, v * 1.21, 2.4, 1.5, 0.7)
    with ctx.workprec(128):
        a, b = [[acb(z.real, z.imag) ** -2 for z in row[:4]] for row in (first, later)]
        answer = c.invert(c.homography(a, b))
    p = {k: float(v.mid()) for k, v in answer.items()}
    np.testing.assert_allclose(
        list(p.values()), [0.8, 1.6, 1.21 / 2.25, 1.2, 0.7, 3 / 1.1], rtol=0, atol=1e-8
    )
    np.testing.assert_allclose(c.predict(p, first), later, rtol=0, atol=1e-8)
    # All four calibrators and the fifth prediction are exactly homogeneous.
    alt = product(4 * u * 1.21, 4 * v * 1.21, 4.8, 3.0, 0.7)
    np.testing.assert_allclose(alt, later, rtol=0, atol=1e-14)
