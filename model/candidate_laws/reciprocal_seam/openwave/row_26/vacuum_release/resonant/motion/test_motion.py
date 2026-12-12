"""Independent displacement signs, range comparison and finite-shell checks."""

import json

import numpy as np
from scipy.linalg import expm

from model.candidate_laws.reciprocal_seam.openwave.row_26.vacuum_release.resonant.motion import (
    certificate,
    release,
)


def test_fock():
    # One finite oscillator. Build the two ordering alternatives and
    # compare by summing amplitudes over every unread occupation.
    u, v = 0.24, -0.11
    a, b = 0.073, 0.115
    t = 0.734
    d = np.arange(18)
    plus = np.diag(np.sqrt(d[1:]), -1)

    def D(w):
        return expm(w * plus - np.conj(w) * plus.T)

    w = np.exp(-1j * t * d)
    for r in (0.0, u, u * np.exp(-0.9j)):
        for sign in (1, 1j):

            def read(s):
                # [source,probe,occupation] with probe amplitudes divided out.
                z = np.zeros((2, 2, len(d)), complex)
                z[0, 0, 0] = 1 / np.sqrt(2)
                z[1, 0] = s * D(r)[:, 0] / np.sqrt(2)
                z[:, 1] = z[:, 0] @ D(v).T
                dz = 0.5j * np.array([z[1] @ D(-u).T, z[0] @ D(u).T])
                for y in (z, dz):
                    y *= w
                    y[:, 1] *= np.exp(-1j * np.array([a, b]))[:, None]
                return np.vdot(dz[:, 0] @ D(v).T, z[:, 1]) + np.vdot(
                    z[:, 0] @ D(v).T, dz[:, 1]
                )

            signal = read(-sign) - read(sign)
            F = np.exp((np.cos(t) - 1) * v * v)
            P = (a + b) / 2 + v * v * np.sin(t)
            W = u * v * np.sin(t)
            X = b - a + 2 * W
            A, formula = release.response(
                np.array([r]),
                np.array([u]),
                np.array([[v]]),
                np.array([[t]]),
                F,
                P,
                X,
                W,
                sign,
            )
            np.testing.assert_allclose(formula, signal, rtol=0, atol=1e-13)
            if r == 0:
                Y = (1 - np.cos(t)) * u * v
                actual = (
                    2
                    * F
                    * A
                    * np.sin(X / 2)
                    * (
                        sign.real * np.sin(P) * np.sinh(Y)
                        - sign.imag * np.cos(P) * np.cosh(Y)
                    )
                )
                assert abs(actual + signal.imag) < 1e-13


def test_distances():
    data = json.loads((release.HERE / "readings.json").read_text())
    for mode, count, at, low in [
        ("high_minus_low", 21, 27, 1.223),
        ("angular_mean", 40, 14, 2.576),
    ]:
        rows = [data["probes"][f] for f in ("9", "43", "21")]
        v = np.asarray([r[mode] for r in rows])
        if v.ndim == 3:
            v = v[:, :, 0]
        scaled = v * np.array([12, 27, 48])[:, None]
        inward = np.where(np.min(scaled, axis=0) > 0)[0]
        ratios = np.max(scaled[:, inward], axis=0) / np.min(scaled[:, inward], axis=0)
        assert len(inward) == count
        assert min(ratios) > low and inward[np.argmin(ratios)] == at
    for r in rows:
        assert not any(r["local_swap"]["0"]["at_12_24_48"])


def test_shell():
    limits, _ = certificate.gap(False)
    assert sum(v[0] for v in limits.values()) == 19980
    assert min(v[1] for (_, body), v in limits.items() if body == "probe") > 0.143
    assert min(v[1] for (_, body), v in limits.items() if body == "source") > 0.10


def test_pair():
    limits, ranges = certificate.gap(True)
    assert sum(v[0] for v in limits.values()) == 17600
    assert min(v[1] for v in limits.values()) > 0.0000515
    assert sum(n for n, _, _ in ranges.values()) == 4400
    # Even the separately sorted lower and upper intervals exclude
    # a common power of graph distance. Check all three summaries.
    for n in range(3):
        labels = []
        for r, s in [(16, 32), (32, 48)]:
            lo = np.log(ranges[r][1][n] / ranges[s][2][n]) / np.log(s / r)
            hi = np.log(ranges[r][2][n] / ranges[s][1][n]) / np.log(s / r)
            labels.append((lo, hi))
        assert labels[0][0] > labels[1][1] + 0.1


def test_all_shell_endpoints():
    values = certificate.separations()
    assert len(values) == 11
    assert sum(n == 9 for n, _ in values.values()) == 10
    assert values[1361][0] == 3
    assert min(lo for _, lo in values.values()) > 3.64e-6
    assert min(lo for f, (n, lo) in values.items() if f <= 497) > 2.54e-5
    assert values[1361][1] > 5.15e-5
