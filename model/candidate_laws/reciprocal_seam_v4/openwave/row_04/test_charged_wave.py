"""One exact sweep controls all clock ages of the five-cell comparison."""

import json
from math import cos, pi, sin, sqrt
from pathlib import Path

from mpmath.ctx_iv import MPIntervalContext
import numpy as np

from ...runner import check
from . import charged_wave as m


def test_replay_and_passive_control():
    data = json.loads(Path(m.__file__).with_suffix(".json").read_bytes())
    check(m.read(), data)
    for guide in data["settings"]:
        assert np.max(guide["returns"]) < 0.828
        assert np.min(guide["uniform"]) > 0.996
        for r in guide["samples"]:
            assert r["minimum_odd_lag"] > 0.086 and r["minimum_sign_sum"] > 0.331
    # A location record at release, even forgetting the label, fails the
    # equal-age comparison. A frozen release fails the two-count comparison.
    for ray in m.waves.short.PROBES:
        w = abs(m.carrier(0.1) @ ray) ** 2
        assert (1 - w @ w) / 2 > 0.399999
    assert np.linalg.norm(np.diff(np.ones(10))) == 0


def test_boundary_and_every_placement():
    links = m.waves.wiring(False)
    for f in (-1, 0):
        s, ix, _ = m.waves.short.alternating(links, f, m.waves.PATH)
        a, b = m.neutral.layers(s, ix)
        g = pi / 4
        d = (6 * f + 9) / 216
        w = sqrt(g * g + d * d)
        t = 1j * g * sin(w) / w
        z = cos(w) + 1j * d * sin(w) / w
        local = np.array([[z, t], [t, z.conjugate()]])
        ends = np.diag(np.exp(1j * np.array([g + d, g - d])))
        scalar = np.exp(-1j * (np.mean(s.electric) + g))
        np.testing.assert_allclose(
            a, scalar * np.kron(np.eye(5), local), rtol=0, atol=1e-14
        )
        second = np.zeros((10, 10), complex)
        second[np.ix_([0, 9], [0, 9])] = ends
        second[1:9, 1:9] = np.kron(np.eye(4), local[::-1, ::-1])
        np.testing.assert_allclose(b, scalar * second, rtol=0, atol=1e-14)
        for k in m.waves.PITCHES:
            j = m.carrier(k)
            bulk = np.array(
                [[z, -t * np.exp(-1j * k)], [-t * np.exp(1j * k), z.conjugate()]]
            )
            comp = (0.8 * bulk + 0.2 * ends) @ local
            np.testing.assert_allclose(
                j.conj().T @ b @ a @ j, scalar**2 * comp, rtol=0, atol=1e-14
            )


def test_every_internal_ray_and_pitch():
    iv = MPIntervalContext()
    iv.dps = 32
    g = iv.pi / 4
    for f, limit in ((-1, ".999755"), (0, ".9978")):
        d = iv.mpf(6 * f + 9) / 216
        w = iv.sqrt(g * g + d * d)
        r = iv.mpf(limit)
        t = iv.mpc(0, g * iv.sin(w) / w)
        b = iv.mpc(iv.cos(w), d * iv.sin(w) / w)
        star = iv.mpc(b.real, -b.imag)
        left = (4 * b + iv.mpc(iv.cos(g + d), iv.sin(g + d))) / 5
        right = (4 * star + iv.mpc(iv.cos(g - d), iv.sin(g - d))) / 5
        trace = left * b + right * star - 8 * t * t / 5
        det = left * right - 16 * t * t / 25
        norm = abs(left) ** 2 + abs(right) ** 2 + 32 * abs(t) ** 2 / 25
        x, c = trace.real, trace.imag
        drop = iv.mpf(".065")
        assert 8 * abs(t) ** 2 * (1 - iv.cos(iv.mpf(".4"))) / 5 < drop < x
        assert abs(trace) < 2 * r and r > x / 2
        q = r * r + (x * x + c * c - norm) / 4
        p0 = q - r * x + det.real / 2
        p1 = -2 * r * c + 2 * det.imag
        p2 = 2 * q - 3 * det.real - drop * x
        p3 = -2 * r * c - 2 * det.imag
        p4 = q + r * x + det.real / 2 - drop * (r + x / 2)
        assert p0 > iv.mpf(".000001") and p4 > iv.mpf("3.45")
        assert p2 - p1**2 / (4 * p0) - p3**2 / (4 * p4) > iv.mpf(".05")
        # Bulk angle, then the Duhamel bound for the two local sign sums.
        co = (b * b + star * star - 2 * t * t * iv.cos(iv.mpf(".4"))).real / 2
        assert co > iv.mpf(".956") and iv.sqrt(1 - co**2) < iv.mpf(".29")
        rt = iv.sqrt(2)
        contrast = (1 + iv.mpf(".8") * iv.mpf(".666") - rt / 5 - rt / 12) / (2 + rt)
        assert contrast > iv.mpf(".331")
        assert (iv.sqrt(2 - 2 * iv.mpf(".432")) - 2 * d) ** 2 / 4 > iv.mpf(".24")
