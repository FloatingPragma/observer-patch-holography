"""Independent comparisons for four writes and two single-contact price tests."""

import numpy as np
import pytest

from . import birth_optical as optical
from . import birth_track as track
from .test_birth_beat import gates, match
from .test_motion import saved


def test_direct_return_on_the_registered_exchange():
    actual = optical.make()
    match(actual, saved("birth_optical"))
    M, b = gates()
    p = [abs(np.vdot(b, np.linalg.matrix_power(M, j) @ b)) ** 2 for j in range(4)]
    for home in actual["panels"]:
        f = home["forecast"]
        d = home["control"]
        np.testing.assert_allclose(d["bare"], p, atol=2e-14, rtol=0)
        assert d["two_miss"] > 0.235 and d["three_minus_two_lower"] > 0.0703
        # On a half-line use t_j = -exp(-2 pi j s) for j=0,1,2,4.
        # Avoid subtracting two numbers rounded to the future endpoint.
        t = -np.exp(-2 * np.pi * 2.56466 * np.asarray([0.0, 1.0, 2.0, 4.0]))
        dt = np.diff(t)
        for k, name in enumerate(["second_over_first", "third_over_first"], start=1):
            lo, hi = f[name]
            assert lo < dt[k] / dt[0] < hi
            np.testing.assert_allclose(
                [lo, hi],
                saved("birth_optical")["panels"][0]["forecast"][name],
                atol=0,
                rtol=1e-6,
            )
        w = dt[0] * 1e-7
        phase = -np.angle(w**2 / (w + 1j * dt[1]) ** 2)
        a, c = f["negative_phase_at_reduced_width"]
        assert 1.54 < a < phase < c < 1.61
        # Synthetic positive control. Matching the predicted second gain
        # must not exclude an actual half-line at this resolution.
        w = dt[0] / d["first_in_widths"][0]
        y = (
            np.abs(
                w**2
                / (w + 1j * (np.r_[t[:3], -np.exp(-6 * np.pi * 2.56466)] - t[0])) ** 2
            )
            ** 2
        )
        ctrl = optical.direct(y, f["second_over_first"])
        assert ctrl["two_miss"] <= 0 and ctrl["three_minus_two_lower"] < 0
    with pytest.raises(ValueError, match="unresolved"):
        optical.predict(
            [[2, 6], [2, 3], [5, 6]], {"period_in_modular_units": [2.55, 2.57]}
        )


def test_measured_path_is_the_one_with_positive_bound():
    U, b = gates()
    q = saved("birth_paths")["example"]
    marks = [(2, 1), (2, 0), (1, 0), (4, 1)]
    assert [tuple(z) for z in q["ordered"]] == marks
    i, j, k, l = (track.PAIRS.index(x) for x in marks)
    probability = abs(b[i] * U[j, i] * U[k, j] * (U @ U)[l, k]) ** 2
    assert abs(probability - q["probability"]) < 3.5e-7
    assert probability > 0.00589
    # The unperturbed layers act by equal coherent mixtures of doing
    # nothing and swapping both position names. Use full matrices here.
    W = np.eye(20)
    for first in (1, 0, 2, 3):
        swaps = np.arange(5)
        swaps[first : first + 2] = [first + 1, first]
        idx = [track.PAIRS.index((swaps[u], swaps[v])) for u, v in track.PAIRS]
        W = ((1 - 1j) * W + (1 + 1j) * W[idx]) / 2
    np.testing.assert_allclose(
        [W[j, i], W[k, j], (W @ W)[l, k]],
        np.array([0.25 - 0.25j, 0.5, 0.3125 + 0.5j]),
        rtol=0,
        atol=1e-14,
    )
    assert np.linalg.norm(np.exp(1j * 3 * 29 / 216) * U - W, 2) < 17 / 72
    # Three steps, determinant computed independently of the frame fit.
    a, b = np.sqrt((1 + np.array([-1, 1]) / np.sqrt(5)) / 2)
    u, v = b - 0.5, (np.sqrt(5) * b - 1) / 2
    frame = track.pilot_frame()[track.LIFT[[i, j, k, l]]]
    assert abs(np.linalg.det(np.diff(frame, axis=0))) == pytest.approx(
        b * (u * (a + b) + a * v) / 2
    )


def test_relative_slopes_on_the_planar_shell():
    rng = np.random.default_rng(20261216)
    p1, p2, d = rng.standard_normal((3, 333, 2))
    p = p1 + p2
    u, v = np.linalg.norm([p1, p2], axis=2)
    q = np.sqrt((u + v) ** 2 - (p * p).sum(axis=1))
    r = p1 - p2 - p * ((u - v) / (u + v + q))[:, None]
    y = (d * r).sum(axis=1)
    z = d[:, 0] * r[:, 1] - d[:, 1] * r[:, 0]
    np.testing.assert_allclose(
        np.hypot(y, z), q * np.linalg.norm(d, axis=1), atol=5e-13, rtol=0
    )
    assert np.max(abs(np.linalg.norm(p1 - p2, axis=1) - q)) > 1
    # A quarter-wave and zero span every true depth. Unbalanced
    # signs retain unit gain but fail the measured angular symmetry.
    f = np.exp(1j * np.outer([1, -1], np.arange(6) * 0.31))
    np.testing.assert_allclose(
        f.conj().T @ f / 2,
        np.cos(np.subtract.outer(np.arange(6) * 0.31, np.arange(6) * 0.31)),
        atol=1e-13,
    )
    assert abs((f.conj().T @ np.diag([0.6, 0.4]) @ f).imag).max() > 0.19
