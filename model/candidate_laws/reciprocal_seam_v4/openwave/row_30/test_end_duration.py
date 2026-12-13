"""Certify the full-path projection of the per-count duration and sweep spacings."""

from itertools import combinations
import json
from pathlib import Path

from mpmath.ctx_iv import MPIntervalContext
import numpy as np

from . import end_duration as m
from ...runner import check

DOC = json.loads(Path(m.__file__).with_suffix(".json").read_bytes())


def adjoint(z):
    # Use explicit interval conjugation also on versions with scalar-only conj.
    return np.array([[x.real - x.imag * 1j for x in row] for row in z.T], dtype=object)


def visit(iv, f, parity):
    """Physical site order. Idle endpoints pay their electric cost too."""
    g = iv.pi / 4
    left = iv.mpf(0) if f is None else iv.mpf(5 * f * f + 4 * (3 + f) ** 2) / 108
    delta = iv.mpf(0) if f is None else iv.mpf(6 * f + 9) / 108
    prices = [left + (j % 2) * delta for j in range(10)]
    h = np.diag(np.array(prices, dtype=object))
    u = np.diag(np.array([iv.exp(-iv.j * x) for x in prices], dtype=object))
    for j in range(parity, 9, 2):
        d = (prices[j + 1] - prices[j]) / 2
        w = iv.sqrt(g * g + d * d)
        phase = iv.exp(-iv.j * (prices[j] + d + g))
        u[j, j + 1] = u[j + 1, j] = phase * iv.j * g * iv.sin(w) / w
        h[j, j + 1] = h[j + 1, j] = -g
        for k, sign in ((j, 1), (j + 1, -1)):
            h[k, k] += g
            u[k, k] = phase * (iv.cos(w) + iv.j * sign * d * iv.sin(w) / w)
    return u, h


def certify_spacing(iv, u):
    z, rays = np.linalg.eig(
        np.array(
            [[complex(float(x.real.mid), float(x.imag.mid)) for x in row] for row in u]
        )
    )

    def interval(x):
        return iv.mpc(float(x.real), float(x.imag))

    # For a normal operator, distance to the spectrum is at most the
    # residual norm on any test vector divided by that vector's norm.
    eps = iv.mpf("1e-10")
    centers = [interval(x) for x in z]
    for i, center in enumerate(centers):
        v = np.array([interval(x) for x in rays[:, i]], dtype=object)
        residual = u @ v - v * center
        assert sum(abs(x) ** 2 for x in residual) < eps**2 * sum(abs(x) ** 2 for x in v)

    def power(z):
        for _ in range(7):
            z = z * z
        return z

    # One uniform delay in 0..127. Compensate for using disk centres when
    # taking powers by |x^128-y^128| <= 128 eps (1+eps)^127.
    for a, b in combinations(centers, 2):
        assert abs(a - b) > iv.mpf(".0956") + 2 * eps
        ratio = (abs(power(a) - power(b)) + 2 * 128 * eps * (1 + eps) ** 127) / (
            128 * (abs(a - b) - 2 * eps)
        )
        assert ratio < iv.mpf(".0415")


def project(iv, u, *operators):
    # A unitary with ten distinct eigenvalues has precisely the powers
    # 0..9 as a basis for its commutant. Use their Hilbert-Schmidt Gram.
    powers = [np.diag(np.array([iv.mpc(1)] * 10, dtype=object))]
    for _ in range(9):
        powers.append(u @ powers[-1])
    v = np.column_stack([t.ravel() for t in powers])
    augmented = adjoint(v) @ np.column_stack([v, *(d.ravel() for d in operators)])
    for j in range(10):
        # Exact pivots are real by Hermiticity of each Schur complement.
        pivot = augmented[j, j]
        assert 0 in pivot.imag and pivot.real > 0
        augmented[j] = augmented[j] * (1 / pivot.real)
        for k in range(10):
            if j != k:
                augmented[k] -= augmented[j] * augmented[k, j]
    return [(v @ col).reshape(10, 10) for col in augmented[:, 10:].T]


def test_replay():
    check(m.read(), DOC)
    assert DOC["delay_draws"] == 10 and DOC["delay_choices"] == 128
    for r in DOC["panels"]:
        assert (
            abs((r["plus"]["mean"] + r["minus"]["mean"]) / 2 - r["marked_mean"]) < 1e-12
        )
        assert r["difference"] < -0.000554
        # At 1e-6 absolute errors per normalized sharp and odd probability,
        # centre the electric reading. The half-range over all fields is 1/24.
        assert 2 * (9 * m.G + 10 / 24) < 15


def test_exact_path():
    iv = MPIntervalContext()
    iv.dps = 65
    cases = (
        (-1, "-.000324312323784445"),
        (0, "-.000277140037067458"),
        (None, "-.000330276771823990"),
    )
    for (f, target), record in zip(cases, DOC["panels"], strict=True):
        assert record["f"] == f
        a, ha = visit(iv, f, 0)
        b, hb = visit(iv, f, 1)
        u = b @ a
        d = (ha + adjoint(a) @ hb @ a) / 2
        certify_spacing(iv, u)
        # Project both preparation matrices independently of projecting D.
        left, right = np.eye(10, dtype=int)[[0, -1]]
        starts = [
            np.outer(left + sign * right, left + sign * right).astype(object) / 2
            for sign in (1, -1)
        ]
        p, plus, minus = project(iv, u, d, *starts)
        assert abs(p[0, -1].real - iv.mpf(target)) < iv.mpf("1e-18")
        # One random delay multiplies each off-diagonal in the U basis by
        # at most .0415. Ten are independent. Use Frobenius norm duality.
        assert sum(abs(x) ** 2 for x in (d - p).flat) < iv.mpf(".732") ** 2
        tail = iv.mpf(".0415") ** 10
        assert tail * iv.sqrt(2) * iv.mpf(".732") < iv.mpf("1.6e-14")
        gap = 2 * p[0, -1].real
        assert abs(gap - record["difference"]) < iv.mpf("1e-12")
        for launch, label in ((plus, "plus"), (minus, "minus")):
            assert sum(abs(x) ** 2 for x in launch.flat) <= iv.mpf("1.0001")
            # A normalized rank-one question costs at most tail because
            # the initial projector has Frobenius norm one. Compare the
            # infinite rates to binary64 finite records with rounding slack.
            obs = record[label]
            price = (d @ launch).trace().real
            assert abs(price - obs["mean"]) < iv.mpf("1e-12")
            for parity, rho in enumerate([launch, a @ launch @ adjoint(a)]):
                for i in range(10):
                    assert abs(rho[i, i].real - obs["sharp"][parity][i]) < iv.mpf(
                        "1e-12"
                    )
                for j in range(parity, 9, 2):
                    k = j + 1
                    odd = (rho[j, j] + rho[k, k] - rho[j, k] - rho[k, j]).real / 2
                    assert abs(odd - obs["odd"][j]) < iv.mpf("1e-12")
