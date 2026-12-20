"""Aperture and optical comparisons in two conditional Maxwell continuations."""

from math import pi
from pathlib import Path
import json
import numpy as np
from scipy.linalg import toeplitz

from . import sky_flux

OUT = Path(__file__).with_suffix(".json")
# The unit is a local active-write interval with light speed one.
L = 0.25


def aperture(s, radius=L):
    return 15 / (16 * radius) * np.maximum(1 - (np.asarray(s) / radius) ** 2, 0.0) ** 2


def volume(radius=L):
    return 4 * pi * radius**4 / 15


def mean(components):
    signed = np.asarray(components).reshape(2, 3).copy().astype(float)
    signed[1] *= -1
    return np.sqrt(2 / 3) * signed


def field(m, t, x, shape, radius=L):
    """Input m is the physical six-vector, t=0 the middle of its window."""
    x = np.asarray(x)
    if shape == "constant":
        return np.broadcast_to(m, x.shape[:-1] + (2, 3))
    if shape != "quadratic":
        raise ValueError("profile")
    e, b = 21 * np.asarray(m) / (16 * radius**2)
    tau = np.asarray(t) - radius
    factor = 2 * tau**2 / 3 + 4 * np.sum(x * x, axis=-1) / 15

    def electric(u, v):
        return (
            factor[..., None] * u
            - 2 / 15 * (x @ u)[..., None] * x
            + 2 / 3 * tau[..., None] * np.cross(x, v)
        )

    return np.stack([electric(e, b), electric(b, -e)], axis=-2)


def incoming(m, n):
    """Maxwell T_kk is the squared norm of this vector for k=(1,-n)."""
    e, b = m[..., 0, :], m[..., 1, :]
    return e - n * np.sum(e * n, axis=-1, keepdims=True) - np.cross(n, b)


def deficit(m, n, shape, radius=L):
    """First loss of beam area per solid angle and unit null coupling."""
    if shape not in ("constant", "quadratic"):
        raise ValueError("profile")
    scale = 1 / 6 if shape == "constant" else 21 / 200
    return scale * radius**4 * np.sum(incoming(m, n) ** 2, axis=-1)


def quantum_windows(size, radius=L):
    """hbar=1. Vacuum covariance of one component and one sufficient gain."""
    if not 0 < radius < 0.5:
        raise ValueError("separate the windows")
    u, w = np.polynomial.legendre.leggauss(32)
    s = u * radius
    weights = radius * w * aperture(s, radius)
    diag = 25 / (8 * pi**2 * radius**4)
    off = [
        weights @ (1 / (pi**2 * (k + s[:, None] - s[None, :]) ** 4)) @ weights
        for k in range(1, size)
    ]
    V = toeplitz(np.r_[diag, off])
    # Bound sum of absolute off-diagonal entries over any number of windows.
    upper = diag + 2 * pi**2 / (90 * (1 - 2 * radius) ** 4)
    return V, upper / 2


def report():
    data = json.loads(sky_flux.OUT.read_text())
    count = max(row["writes"] for row in data["cases"].values())
    vacuum, gain2 = quantum_windows(count)
    n = np.vstack([np.eye(3), -np.eye(3)])
    outputs = {}
    for key, row in data["cases"].items():
        m = np.stack([mean(x["mean"]) for x in row["records"]])
        # Six axes integrate the degree-two angular pattern exactly.
        values = {}
        for shape in ("constant", "quadratic"):
            losses = deficit(m[:, None], n, shape) / volume()
            total = 4 * pi * losses.mean(axis=1)
            values[shape] = dict(
                sum=float(total.sum()),
                per_write=total.tolist(),
                six_directions=losses.sum(0).tolist(),
            )
        np.testing.assert_allclose(
            values["quadratic"]["sum"], row["cone_floor"], atol=1e-10
        )
        outputs[key] = values
    return dict(
        receipts=data["receipts"],
        L=L,
        quantum=dict(
            size=count,
            variance=float(vacuum[0, 0]),
            lag_one=float(vacuum[0, 1]),
            sufficient_gain_sq=gain2,
            least_noise_eigenvalue=float(
                np.linalg.eigvalsh(2 * gain2 * np.eye(count) - vacuum)[0]
            ),
        ),
        cases=outputs,
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2, allow_nan=False) + "\n")
