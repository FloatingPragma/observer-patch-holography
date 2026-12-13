"""Check the calibrated impulse, the inverse, and what matched probes can distinguish."""

from fractions import Fraction
from itertools import product
import json
from pathlib import Path

import numpy as np

from ...runner import check
from ...research.observer_clock.action import source
from . import probe


def test_receipt():
    fixed = json.loads(Path(probe.__file__).with_suffix(".json").read_bytes())
    check(probe.read(), fixed)
    strict = fixed["cases"]["strict"]
    assert abs(strict["held"][-1] - strict["terminal_only"][-1]) > 0.05


def test_calibration():
    c, ix, _, _, _, _, h, *_ = probe.apparatus()
    law = source.face_step(c)
    for i, j in enumerate(ix[:2]):
        e = [Fraction(0)] * len(c.seams)
        b = [row.get(j, Fraction(0)) for row in law[0]]
        for t in range(probe.SIZE):
            e, b = source.advance(law, e, b)
            assert not any(c.divergence(e).values())
            np.testing.assert_allclose(
                h[:, t, i], [-3 * float(e[k]) for k in ix[2:]], rtol=0, atol=1e-14
            )


def test_inverse_error_box():
    *_, h, _, _ = probe.apparatus()
    n = probe.SIZE
    p = np.zeros((n, 3))
    terminal_error, receiver_error = 2.82e-6, 8.5e-6
    worst = np.zeros((2, n))
    for signs in product((-1, 1), repeat=2 * n):
        p[np.arange(n), 2 - np.arange(n) % 2] = terminal_error * np.array(signs[:n])
        y = receiver_error * np.array(signs[n:])
        x, s, bx, bs = probe.infer(h, p, y, terminal_error, receiver_error)
        worst = np.maximum(worst, np.abs([x, s]))
    np.testing.assert_allclose(worst, [bx, bs], rtol=0, atol=1e-15)


def test_disjoint_bands():
    # Use the least total squared mode amplitudes with the same two local
    # inputs through three contacts, normalizing the first A reading to one.
    _, ix, _, _, unit, rot, _, wave, mean = probe.apparatus()
    t = probe.WEAK
    modes = np.stack([unit[ix] * np.real(rot**j) for j in range(t + 1)])
    left, right = np.split(modes[:-1, :2].reshape(2 * t, -1), 2, axis=1)
    design = np.vstack([np.column_stack([left, -right]), np.r_[left[0], np.zeros(13)]])
    x, _, rank, _ = np.linalg.lstsq(design, np.r_[np.zeros(2 * t), 1], rcond=None)
    assert rank == 2 * t + 1 and np.linalg.norm(x) < 10
    lo, hi = modes[:, :, :13] @ x[:13], modes[:, :, 13:] @ x[13:]
    np.testing.assert_allclose(lo[:-1, :2], hi[:-1, :2], rtol=0, atol=1e-13)
    assert abs(lo[t, 1] - hi[t, 1]) > 0.007
    a, b = (
        probe.run(wave[: t + 1], mean[: t + 1] + probe.AMPLITUDE * drive, 8)
        for drive in (lo, hi)
    )
    check(a, b)
