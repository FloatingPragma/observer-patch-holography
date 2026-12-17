"""Independent impulse, rank, aperture and clock-mixing controls."""

import json
from fractions import Fraction as F
from itertools import product
from math import sqrt

import numpy as np

from ... import charts
from . import joint_audit
from . import sky_aperture as ap
from .test_motion import same, saved


def test_records():
    same(json.loads(json.dumps(ap.make())), saved("sky_aperture"))
    tape = saved("sky_aperture_tapes")
    assert tape["meters"]["trials"] == 256 * 2**50
    assert tape["run"] == "level202-r3000"
    h = charts.booked_generators()[:, :3, :3]
    np.testing.assert_allclose(h[1], h[2].conj(), atol=1e-12)
    # Separate implementation with all guard and spectator fluxes retained.
    _, edges, _, means, _ = joint_audit.survey()
    y = 9 * np.diff(means["V"] - means["P"], axis=0)
    np.testing.assert_allclose(
        y[:, edges.index("PV")], np.array(tape["first"])[:, 0], atol=1e-11
    )
    np.testing.assert_allclose(
        -y[:, edges.index("WZ")], np.array(tape["first"])[:, 1], atol=1e-11
    )
    assert np.max(abs(y[:, edges.index("PW")] - np.array(tape["first"])[:, 0])) > 0.5


def test_meter_margin():
    m = saved("sky_aperture")["meters"]
    assert max(m["forward_reverse_held_error"]) < m["increment_radius"] < 5.85e-6
    y = np.array(m["rank_certificate"]["rounded_times_1e7"]) / 1e7
    # The two-norm bound is independent of the rational infinity norm test.
    u, s, v = np.linalg.svd(y)
    assert min(s) > 4 * 6e-6
    reduced = y - min(s) * np.outer(u[:, -1], v[-1])
    assert np.linalg.matrix_rank(reduced) == 3
    assert np.max(abs(y - reduced)) > 6e-6
    py = np.array(m["measured_PVWZTX"])
    assert np.max(abs(py[:, 0] - py[:, 1])) < 2 * m["increment_radius"]
    assert np.max(abs(py[:, 2] - py[:, 3])) < 2 * m["increment_radius"]
    assert abs(py[1, 2] - 1 / 27) < m["increment_radius"]


def test_modular_cyclicity_and_triangle():
    tape, d, lap, r, depth = ap.inputs()
    p = ap.P
    for m in depth:
        # Row reduction on the dual observability matrix, independently mod 65537.
        assert ap.cyclic(d[:m], lap[:m, :m].T, r[0, :m]) != 0
        q = 65537
        mat = lap[:m, :m] * np.array([pow(int(v), -1, q) for v in d[:m]]) % q
        u = r[0, :m].copy()
        basis = {}
        for _ in range(m):
            v = u.copy()
            for pivot, w in basis.items():
                v = (v - w * v[pivot]) % q
            i = int(np.flatnonzero(v)[0])
            basis[i] = v * pow(int(v[i]), -1, q) % q
            u = (mat @ u) % q
        assert len(basis) == m
    assert p == 1000003 and tape["sites"] == "PWTX"
    assert ap.cyclic(d[:3], lap[:3, :3], r[0, :3]) == 0
    triangle = saved("sky_aperture")["clamped_triangle"]
    w, t = (complex(*v) for v in triangle["W_T"])
    assert abs(2 * t + w + 1) < 1e-12 and abs(w.imag - 1 / sqrt(3)) < 1e-12
    assert abs(t.imag + 1 / sqrt(12)) < 1e-12
    # Standing, real rank-one filters and the two senses of a circular filter.
    for k, l in product((-1, 0, 1), repeat=2):
        z = np.array([0, 1, -1]) + complex(k, l) * np.array([2, -1, -1])
        cross = r[:3, :3] @ (z * z.conj().dot(r[0, :3]))
        assert 2 * cross[2] + cross[1] + cross[0] == 0
        assert cross[2].imag * cross[1].imag <= 0


def test_exact_limited_neighbourhood():
    cfg = saved("phase_chart")["support"]
    d = cfg["areas"]

    # Directly sum seam contributions on the retained vertices with rational
    # half-edge data. No construction of the normalised field matrix.
    def advance(u):
        z = [-6 * v for v in u]
        for *_, i, j in cfg["field"]:
            q = u[i] / d[i] - (u[j] / d[j] if j >= 0 else 0)
            z[i] += q
            if j >= 0:
                z[j] -= q
        return z

    v = [F(0) for _ in d]
    v[1], v[2] = F(1), F(-1)
    u = [F(0) for _ in d]
    r = u.copy()
    for i, c in enumerate((2134, -5604, -806, 799, 152)):
        assert all(not w for w in v[cfg["upto"][i] :])
        u = [y + F(c, 1000) * z for y, z in zip(u, v, strict=True)]
        k = (0, -45, 32, 0, 0)[i]
        r = [y + k * z for y, z in zip(r, v, strict=True)]
        if i < 4:
            v = advance(v)
    r[1] -= F(509, 12)
    r[2] += F(509, 12) - F(205, 6)
    r[0] -= F(323, 12)
    r[3] += F(323, 12)
    r[16] += F(205, 6)
    assert sum(z * z / a for z, a in zip(r, d, strict=True)) == F(6442759, 240)
    assert (323 * 0.910 + 410 * 0.719) / 12 > 0.299 * sqrt(6442759 / 240)
    u[0] -= 4
    u[3] += 4
    u[2] -= 5
    u[16] += 5
    assert sum(z * z / a for z, a in zip(u, d, strict=True)) == F(
        230343113929848683, 6998400000000000
    )
    assert 1 / (0.5 + 7.235**2 / 32.92) < 0.48
    assert 1 / (0.5 + 7.235**2 / 32.92 + 0.80**2 / 1.5) < 0.40


def test_mixing_control():
    rec = saved("sky_aperture")["two_line_control"]
    assert rec["lines"] == [51, 55] and rec["selected"]["stop"] == 936
    assert rec["min_T_error"] < 0.002 and 0.01 < rec["next_pair_error"]
    w, t, x = (complex(*v) for v in rec["selected"]["W_T_X"])
    assert 0.61 < w.imag < 1.1 and 0.61 < t.imag < 1.1
    assert w.real > 1.1 and x.real < 0
    assert all(z[1] < -0.9 for z in rec["half_beat_later"]["W_T_X"][:2])
    # Reversing the sense of time conjugates the analytic cross signal.
    _, d, lap, raw, _ = ap.inputs()
    eigen, u = np.linalg.eigh(lap / np.sqrt(np.outer(d, d)))
    th = np.arccos(1 - eigen / 18)
    coeff = raw / np.sqrt(d) @ u
    ix = rec["lines"]
    z = coeff[:, ix] @ (np.exp(1j * 936 * th[ix]) * coeff[0, ix] / np.sin(th[ix]))
    np.testing.assert_allclose(z[1:] / z[0], np.conjugate([w, t, x]), atol=1e-7)


def test_extra_meter_on_seams():
    tape, d, _, raw, _ = ap.inputs()
    cfg = saved("phase_chart")["support"]
    z = np.vstack((np.eye(len(d)), np.zeros(len(d))))
    c = np.array([z[i] - z[j] for *_, i, j in cfg["field"]])
    taps = np.zeros((4, len(c)))
    for i, site in enumerate((0, 2, 4, 5)):
        j, h = tape["ports"][site]
        taps[i, j] = h
    assert np.array_equal(taps @ c, raw)

    def shift(weight):
        return c @ ((c.T @ weight) / d) - 6 * weight

    v = shift(taps[0])
    meter = 32 * shift(v) - 45 * v - np.array([509, 323, 410, 0]) @ taps / 12
    projected = (meter @ c) / np.sqrt(d)
    np.testing.assert_allclose((raw / np.sqrt(d)) @ projected, 0, atol=1e-10)
    assert abs(projected @ projected - 6442759 / 240) < 1e-8
    assert (abs(meter) > 1e-8).sum() == 71
    assert np.linalg.norm(meter, ord=1) / np.linalg.norm(projected) < 21.39
