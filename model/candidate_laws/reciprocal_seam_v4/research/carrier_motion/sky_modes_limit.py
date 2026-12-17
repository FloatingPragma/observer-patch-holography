"""Regular continuations of the two signed directions, in the bulk Maxwell tests."""

import json
from math import ceil, cos, exp, pi, sin, sqrt

import numpy as np
from scipy.integrate import quad

from . import sky_modes as modes
from . import sky_signal as s
from .sky_signal_train import UNIT


def angular(N):
    # The rotation taking the north pole to n with no additional roll.
    # Columns give the images of the two polar basis vectors.
    q = np.zeros((3, 2))
    for z in (np.arange(N) + 0.5) * 2 / N - 1:
        for angle in (np.arange(N) + 0.5) * 2 * pi / N:
            a = sqrt(1 - z * z) * np.array([cos(angle), sin(angle)])
            R = np.vstack([np.eye(2) - np.outer(a, a) / (1 + z), -a])
            assert np.max(abs(R.T @ R - np.eye(2))) < 1e-12
            assert np.max(abs(np.r_[a, z] @ R)) < 1e-12
            q += R
    return q / (2 * pi * N)


def exact(tau):
    f = quad(lambda k: 2 * k**3 * exp(-(k**2)) * cos(k * tau), 0, np.inf, epsabs=1e-13)[
        0
    ]
    speed = quad(
        lambda k: -2 * k**4 * exp(-(k**2)) * sin(k * tau), 0, np.inf, epsabs=1e-13
    )[0]
    return 3 * UNIT / (4 * pi) * np.array([[f + 0.5, s.V0, 0.0], [speed, 0.0, 0.0]])


def finite(m, N, w, case):
    # Retain only a small reciprocal window. The following is a numerical
    # convergence check. The limit proof uses the infinite regular lattice.
    R = (m * N) ** 2
    size = 64 * R + 16
    k = ceil(16 * size / (2 * pi * R))
    omega = np.arange(-k, k + 1) * (2 * pi / size)
    x, y = omega[:, None], omega[None, :]
    v = (np.sin(x / 2) ** 2 + np.sin(y / 2) ** 2 + np.sin((x - y) / 2) ** 2) / 9
    theta = 2 * np.arcsin(np.sqrt(v))
    heat = s.NORM * R**3.5 * np.exp(24 * R**2 * np.log1p(-v)) / size**2
    dt = s.C0 / (3 * R)
    lag = round(1 / dt)

    def edge(e):
        i, j = e[0]
        p, q = s.sub(*e)
        return -np.exp(1j * (x * i + y * j)) * np.expm1(-1j * (x * p + y * q))

    _, _, adj = s.chart(case)
    a, b = case["receiver"]
    near = [p for (left, right), p in adj.items() if left == a and right != b]

    def vectors(edges):
        return np.array([s.sub(*t) for t in edges]) @ np.array(
            [[1.0, 0.0], [0.5, s.V0]]
        )

    axes = vectors(w["dual_edges"])
    frame = np.stack([axes[0], (axes[1] - 0.5 * axes[0]) / s.V0])
    assert np.max(abs(frame @ frame.T - np.eye(2))) < 1e-12
    basis = angular(N) @ frame
    src = []
    for e in w["dual_edges"]:
        dx, dy = s.sub(*e)
        p = w["row_sign"] * (dx * x + dy * y)
        # Geometric sum of the 2m adjacent translations, evaluated continuously at zero.
        factor = (
            np.exp(0.5j * (2 * m - 1) * p)
            * 2
            * m
            * np.sinc(m * p / pi)
            / np.sinc(p / (2 * pi))
        )
        src.append(1.5 * heat * edge(e) * factor)

    def receive(q):
        readings = [np.sum(q * edge(z).conj()).real for z in near]
        return basis @ np.linalg.solve(vectors(near), readings)

    out = {}
    for label, delay in (("unit", lag), ("one_write", 1), ("coincident", 0)):
        field = receive(src[0] * np.cos(theta * delay) + src[1])
        deriv = receive(-src[0] * np.sin(theta * delay) * np.sin(theta) / dt)
        out[label] = {
            "delay": delay * dt,
            "electric": field.tolist(),
            "derivative": deriv.tolist(),
            "oriented_area": float(np.cross(field, deriv)[2]),
        }
    return {"m": m, "N": N, "R": R, "responses": out}


def make():
    tape = json.loads(modes.TAPES.read_bytes())
    assert tape["manifest_sha256"] == s.digest(s.cf.MANIFEST)
    model = json.loads(s.cf.SOURCE.read_bytes())["cases"]
    arms = [
        finite(m, 4, w, model[i])
        for i, w in zip((1, 3), tape["windows"], strict=True)
        for m in (1, 4, 16, 32)
    ]
    limit = exact(1.0)
    return {
        "manifest_sha256": tape["manifest_sha256"],
        "electric": limit[0].tolist(),
        "derivative": limit[1].tolist(),
        "oriented_area": float(np.cross(*limit)[2]),
        "checks": arms,
    }


if __name__ == "__main__":
    print(json.dumps(make(), indent=2, sort_keys=True))
