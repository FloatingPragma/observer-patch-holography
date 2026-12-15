"""Check recovered wave profiles, angular rule and stress in an independent frame."""

from fractions import Fraction
import json

import numpy as np

from . import harmonic_stress as h


def test_sky():
    nu, w = h.sky()
    assert len(w) == 30
    # Sign and permutation symmetry leave two pure even moments through order 4.
    q = Fraction(19, 144)
    assert q / 3 + (1 - q) * Fraction(3**4 + 4**4, 3 * 5**4) == Fraction(1, 5)
    assert (1 - q) * Fraction(3**2 * 4**2, 3 * 5**4) == Fraction(1, 15)
    np.testing.assert_allclose(nu.T @ (w[:, None] * nu), np.eye(3) / 3, atol=1e-14)
    gram = np.einsum("i,ij,ik,il,im->jklm", w, nu, nu, nu, nu)
    pair = np.einsum("ij,kl->ijkl", np.eye(3), np.eye(3))
    np.testing.assert_allclose(
        15 * gram, pair + pair.swapaxes(0, 2) + pair.swapaxes(0, 3), atol=1e-14
    )


def test_trigger_and_tape():
    saved = json.loads(h.OUT.read_bytes())
    new = h.report()
    for field in ("calibration_sha256", "manifest_sha256", "group", "field"):
        assert new[field] == saved[field]
    r = h.t.pair.r
    key, _ = r.v.find(r.md.GROUP)
    effect = h.t.pair.taps(key, 0, 5)["24"][5]
    k = h.t.pair.calibrate(effect)
    base = k[0] ** 2 - k[1:] @ k[1:]
    np.testing.assert_allclose(
        k / np.sqrt(base), saved["gain_coefficients"], rtol=1e-13
    )
    np.testing.assert_allclose(
        new["sweeps_0_to_4_XY"], saved["sweeps_0_to_4_XY"], atol=1e-14
    )
    np.testing.assert_allclose(new["h"], [0, -1, 0, 0, 0], atol=1e-14)
    u = np.asarray(saved["gain_coefficients"])
    flat = h.frame(u)
    np.testing.assert_allclose(flat @ h.ETA @ flat.T, h.ETA, atol=1e-14)
    np.testing.assert_allclose(flat @ u, [1, 0, 0, 0], atol=1e-14)
    for n, receipt in saved["trials"].items():
        for field, val in receipt.items():
            np.testing.assert_allclose(new["trials"][n][field], val, atol=1e-11, rtol=0)
        read = h.pulse(u, int(n), np.array(saved["h"]))
        for delta in (np.zeros(4), np.array([1, 0, -1, 2]), np.array([-1, 2, 1, -1])):
            point = h.CENTRE + h.STEP * delta
            x, y = flat[1:3] @ point
            target = (1 + x**2 - y**2 + np.array([1, -1]) * (u @ point)) / 2
            np.testing.assert_allclose(read(point), target, atol=1e-13, rtol=0)
        psi, U, box, conf, extra = h.sources(u, read)
        a = u @ h.CENTRE
        assert abs(U - a**3) < 1e-13 and abs(box) < 1e-11
        # Independent calculation by conformal transport of the flat stress.
        np.testing.assert_allclose(conf, np.diag([0, -1, 1, 0]) * a**5 / 3, atol=1e-11)
        np.testing.assert_allclose(
            extra, np.diag([-12 * a**3, -2 * a**5, 2 * a**5, 0]), atol=1e-11
        )
        np.testing.assert_allclose(
            (conf + extra / 12).diagonal(), [-U, -(a**5) / 2, a**5 / 2, 0], atol=1e-11
        )
        # A constant flat plateau changes U to A². The first derivative
        # coupling to Box R is then visible despite the same background R.
        _, base, slope, _, _ = h.sources(u, lambda _: np.array([1.0, 0.0]))
        assert abs(slope - 2 * base) < 1e-12 and slope > 0.5
        frozen = h.t.guide.ordered(h.t.guide.tapes(4, 0))
        np.testing.assert_allclose(
            h.pulse(u, int(n), 2 * frozen.imag)(h.CENTRE), [0, 0]
        )
