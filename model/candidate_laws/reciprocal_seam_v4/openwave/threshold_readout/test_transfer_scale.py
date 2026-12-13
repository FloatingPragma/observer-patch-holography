"""Check pitch calibration, two-encounter laws and independent flight controls."""

import json
from pathlib import Path

from mpmath import iv
import numpy as np
import sympy as sp

from ...runner import check
from . import transfer_scale as m

SAVED = json.loads(Path(m.__file__).with_suffix(".json").read_bytes())


def test_apertures_and_two_count_rays():
    for k, r, t in [(m.KL, m.L, m.TL), (m.KR, m.R, m.TR)]:
        n = len(t)
        rays = t.conj().T.copy()
        np.testing.assert_allclose(t @ rays, np.eye(n), rtol=0, atol=2e-14)
        pitch = np.exp(2j * np.pi * k / (n // 2))
        np.testing.assert_allclose(
            np.roll(rays, -2, axis=0), rays * pitch, rtol=0, atol=2e-14
        )
        # Independent one-sweep calibration on a periodic extension only.
        for shift in [0, 1]:
            a = np.arange(shift, n, 2)
            b = (a + 1) % n
            hop = (1 + 1j) / 2 * (rays[a] - rays[b])
            rays[a] -= hop
            rays[b] += hop
        lam = np.ones(n, complex)
        np.divide(2 * r * r - 1j, 2 * r * r + 1j, out=lam, where=np.isfinite(r))
        np.testing.assert_allclose(t @ rays, np.diag(lam), rtol=0, atol=2e-14)
        regular = np.isfinite(r)
        np.testing.assert_allclose(
            abs(pitch[regular] - 1) * abs(r[regular]), abs(lam[regular] + 1), atol=1e-13
        )


def test_two_body_identities():
    r, t = sp.symbols("r t", real=True)
    i = sp.I
    h, k = (1 + i) / 2 + i * r, (1 + i) / 2 + i * t
    a, b = (1 - i) / 2, (1 + i) / 2

    def scatter(phase):
        def mismatch(x, y):
            wx, wy = (x - 1 - i) / x, (y - 1 - i) / y
            return phase * wy - (a + b * wx) * (b + a * wy)

        return sp.cancel(-mismatch(h, k) / mismatch(k, h))

    symmetric = scatter(1)
    assert sp.cancel(symmetric - (i * (r - t) + 1) / (i * (r - t) - 1)) == 0
    assert scatter(-i) == -1
    for phase, width in [(-i, 1), (-1, (r * r + t * t) / (2 * r * t - 1))]:
        odd = scatter(phase)
        assert (
            sp.cancel(i * (r - t) * (symmetric + odd) - width * (symmetric - odd)) == 0
        )


def test_same_aperture_and_separation():
    p = m.packet(True)
    assert 0.74428 < m.norm(p) < 0.74429
    incoming = m.TR @ p[m.START :]
    assert m.norm(incoming[abs(m.KR) > 1]) < 1e-26
    assert m.norm(p[: m.START]) == 0
    # This charge aperture sees every unchanged launch. Meter is independent of probe.
    for d in m.c.SETTINGS:
        np.testing.assert_array_equal(m.packet(False), m.c.m.prepare(d, 46)[1])
        for (a, b), (lo, hi) in zip(m.BINS, [(14, 19), (21, 26)], strict=True):
            i, j = m.select(d, a, b)
            q = abs(m.KR[j, None] - np.arange(-1, 2))
            assert min(q.ravel()) == lo and max(q.ravel()) == hi
            assert len(i) == 100
            r, t = m.R[j], m.L[i]
            assert np.all(4 * r / (1 + 2 * r * r) > 4 * t / (1 + 2 * t * t))
            assert np.all(2 * r * t < 1)


def test_decode_and_precision():
    err = 1.00001e-7
    for trial in SAVED["runs"]:
        for n, p in enumerate(trial["ports"]):
            rates = {k: iv.mpf([v - err, v + err]) for k, v in p.items()}
            w, signed, parallel, residual = m.decode(**rates, xp=iv)
            assert rates["left"] > 0.008 and rates["right"] > 0.004
            if trial["full_swap"]:
                assert signed < -0.18 and rates["unit"] > 0.008
                assert rates["full"] < 0.00112
                continue
            joint, reverse = trial["separate"][n]
            assert rates["right"] > 280 * (joint + err) and reverse > 0
            if trial["u"]:
                assert residual > 0.0027 and rates["unit"] > 0.0008
                if not trial["incoming_meter"]:
                    assert abs(parallel) > 0.00032
            else:
                assert residual < 0.00002 and rates["unit"] < 0.000004
                assert rates["full"] > 0.016
                assert 0.994 < w and w < 1.013
                if not trial["incoming_meter"]:
                    assert 0.9994 < w and w < 1.0001
                    assert abs(parallel) < 0.000041


def test_replay():
    check(m.read(), SAVED)


def test_reserved_stop():
    assert SAVED["held_counts"] == 400 and len(SAVED["held"]) == 4
    for trial in SAVED["held"]:
        for p in trial["ports"]:
            err = 1.00001e-7
            rates = {k: iv.mpf([v - err, v + err]) for k, v in p.items()}
            w, _, _, residual = m.decode(**rates, xp=iv)
            if not trial["u"]:
                assert 0.97 < w and w < 1.03
                assert rates["unit"] < 0.00002
            elif trial["d"] == 25 / 24:
                assert residual > 0.001
