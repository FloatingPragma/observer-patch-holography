"""Checks on count probabilities, finite wave completions and exact support rank."""

import json

import numpy as np
import sympy as sp

from . import late_modes as m


def test_late_and_early_instruments():
    receipt = json.loads(m.OUT.read_bytes())
    fresh = m.report()
    for key in ("order", "holders", "release", "manifest_sha256", "continuing_marks"):
        assert receipt[key] == fresh[key]
    for key in ("late_mismatch", "native_traces", "fourth_power_gap", "gram_min"):
        np.testing.assert_allclose(fresh[key], receipt[key], atol=2e-10, rtol=0)
    for one, two in zip(
        [*receipt["through_two"], receipt["through_three"]],
        [*fresh["through_two"], fresh["through_three"]],
        strict=True,
    ):
        for key in one:
            np.testing.assert_allclose(one[key], two[key], atol=2e-10, rtol=0)
    # Recompute from both rounded mismatch tables only.
    early = json.loads(m.v.OUT.read_bytes())
    freq = np.concatenate(
        (np.array(early["reference_mismatch"])[:, :8, :8], receipt["late_mismatch"])
    )
    replay = m.predictions(1 - 9 * freq / 4)
    np.testing.assert_allclose(
        receipt["native_traces"], replay["native_traces"], atol=1e-8, rtol=0
    )
    assert replay["gram_min"] > 0.0048 > 24 * 9 / 4 * 0.00008
    assert min(replay["fourth_power_gap"]) > 0.019
    assert replay["through_three"]["fourth_trace"] < -5.39
    assert replay["native_traces"][4] > -0.056
    # Compare the three fitted contractions, also checking the power data
    # via diagonal mode sums instead of the block recurrence.
    g, c, d, e, _ = freq
    lower = np.linalg.cholesky(1 - 9 * g / 4)
    transform = np.linalg.inv(lower)
    a, j, k = (transform @ (1 - 9 * (x + x.T) / 8) @ transform.T for x in (c, d, e))
    u = np.linalg.cholesky((np.eye(8) + j) / 2 - a @ a)
    inv = np.linalg.inv(u)
    b = inv @ ((k + 3 * a) / 4 - a @ a @ a - a @ u @ u.T - u @ u.T @ a) @ inv.T
    for choice, ref in zip(
        [-0.1 * np.eye(8), 0.1 * np.eye(8), b],
        [*replay["through_two"], replay["through_three"]],
        strict=True,
    ):
        vals, vectors = np.linalg.eigh(np.block([[a, u], [u.T, choice]]))
        assert abs(vals).max() < 0.973
        trials = [
            (vectors[:8] * np.cos(n * np.arccos(vals))) @ vectors[:8].T
            for n in range(5)
        ]
        np.testing.assert_allclose(trials[:3], [np.eye(8), a, j], atol=2e-10, rtol=0)
        if "third_trace" in ref:
            np.testing.assert_allclose(
                trials[3].trace(), ref["third_trace"], atol=2e-10
            )
        else:
            np.testing.assert_allclose(trials[3], k, atol=2e-10, rtol=0)
            np.testing.assert_allclose(
                trials[4].trace(), ref["fourth_trace"], atol=2e-10
            )


def test_rank_on_every_full_support_preparation():
    # The real columns below are Z, T Z, (2T²-I)Z on all 42 singlet columns.
    w, flags, rows = m.v.prepare()
    flags = flags[:8]
    parts = []
    for n in range(3):
        real = np.zeros((8, *w.shape), dtype=np.int64)
        imag = real.copy()
        for sign in (-1, 1):
            f = w, 0 * w
            for _ in range(n):
                f = m.v.integer_step(f, rows, sign)
            f = (flags * f[0], flags * f[1])
            for _ in range(n):
                f = m.v.integer_step(f, rows, -sign)
            real += f[0]
            imag += f[1]
        parts.append(np.stack([real, imag], axis=1).reshape(8, -1) % 101)
    h = np.concatenate(parts)
    assert h.shape == (24, 2 * 1680 * 42)
    assert 100**2 * h.shape[1] < 2**31
    assert sp.Matrix((h @ h.T) % 101).det() % 101 != 0
