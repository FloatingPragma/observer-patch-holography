"""Conjugation-even controls at the four-stop perturbation and held launch."""

import json

import numpy as np

from . import past_price as past


def test_local_odd_direction_and_even_comparisons():
    eye = np.eye(27)
    left, right, flip = (
        eye.reshape((3,) * 6).swapaxes(i, j).reshape(27, 27)
        for i, j in ((0, 1), (1, 2), (0, 2))
    )
    step = 1 / past.AMPLITUDE
    for t, x in past.stops():
        if t not in (1, 2):
            continue
        cut = "BA"[t % 2]
        rot = right @ left if cut == "B" else left @ right
        d_op = 0.5j * (rot - rot.T)
        assert np.array_equal(d_op.conj(), -d_op)
        assert np.array_equal(flip @ d_op @ flip, -d_op)
        assert np.trace(d_op @ d_op) == 12
        refs = past.m.e.triples(past.s.full_reference(cut))
        changes = past.m.e.triples(past.marginal(x, [1, 2, 3, 4]))
        for j, (base, dx) in enumerate(zip(refs, changes, strict=True)):
            sign = (-1) ** (t + j)
            assert np.array_equal(dx, sign * 81 * d_op)
            delta = dx / (past.NORM * past.SIZE)

            def both(rho):
                # Coincidence from the expectation of the permutation and
                # total swap sign on a separate pair of independent copies.
                z = np.trace(rot @ rho)
                return np.array([(1 + 2 * abs(z) ** 2) / 3, np.trace(rho @ rho).real])

            def slope(rho):
                return (both(rho + step * delta) - both(rho - step * delta)) / (
                    2 * step
                )

            observed = sign * slope(base)
            np.testing.assert_allclose(
                observed, [-0.01070743233, -0.00133842904], atol=1e-10, rtol=0
            )
            np.testing.assert_allclose(
                slope(base.conj()), -slope(base), atol=1e-12, rtol=0
            )
            np.testing.assert_allclose(slope(base.real), 0, atol=1e-12, rtol=0)


def test_coincidence_does_not_determine_boundary_term():
    # Use the deposited resolved labels, then independently propagated pulse.

    rows = json.loads(past.OUT.read_text())["stops"]["1"]["label_frequencies"][0]
    low, base, high = np.asarray(rows) / past.SCALE
    e = past.m.e
    q = np.repeat(e.VALUES, e.RANKS)

    def phases(x):
        s, lower, h, a = np.add.reduceat(x, [0, 10, 18, 26])
        return np.array([s + a, lower, h])

    a, b = phases(low), phases(high)
    assert 0.00005353 < b @ b - a @ a < 0.00005354
    gain = -float(past.s.calibration()[2]) * ((high - low) @ q) / (b @ b - a @ a)
    assert abs(gain - 4.561481) < 1e-5
    pulse = past.m.changes()[1, 0]
    held = 2 * phases(base) @ phases(pulse)
    assert abs(held + 0.252578609) < 1e-8
    error = -np.log(base) @ pulse + gain * held
    assert -0.54773 < error < -0.54770
