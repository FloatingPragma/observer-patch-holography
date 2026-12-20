"""Point forecasts in record order. Contrasts use the full delivery after sealing."""

from itertools import chain
import json
from math import sqrt
import numpy as np
from scipy.stats import norm
from . import read, settle

ALPHA = 0.01 / 30


def measured(t, c, p):
    kick = (6 / np.abs(c).sum(1))[:, None] * c @ p / 3
    angles = (2 * t["rate"][:, :, 1] - 3 * t["rate"][:, :, 3]) / 5
    return -angles @ kick, kick.T @ kick * (39 / 25)


def forecasts(j, h, a):
    # Avoid cancellation and any numerical dependence on the current reading.
    def prefix(z):
        return np.vstack([np.zeros_like(z[:1]), np.cumsum(z[:-1], axis=0)])

    x = np.zeros_like(j)
    b = h[0].copy()
    for i in range(1, len(x)):
        x[i] = x[i - 1] + j[i - 1] + b
        b -= a * x[i]
    return dict(
        measured=prefix(j + h), transfer=prefix(j), step=x, zero=np.zeros_like(x)
    )


def remove(v, f, a):
    """Complement of every free homogeneous solution and one driven column."""
    t = np.arange(len(v))
    if a == 0:
        base = np.column_stack([np.ones_like(t), t])
    else:
        angle = 2 * np.arcsin(np.sqrt(a) / 2)
        base = np.column_stack([np.cos(angle * t), np.sin(angle * t)])
    q = np.linalg.qr(base)[0]

    def out(y):
        return y - q @ (q.T @ y)

    z = out(read.particular(f, a))
    r = out(v)
    return r - z * (np.sum(z * r) / np.sum(z * z)) if np.linalg.norm(z) > 1e-10 else r


def contrast(delta, direction):
    size = np.linalg.norm(direction)
    if size < 1e-10:
        return None
    z = float(np.sum(delta * direction) / (size * sqrt(3)))
    tail = float(norm.sf(z))
    return dict(z=z, tail=tail, aligned=tail < ALPHA, norm=float(size))


def absolute(residual, Q):
    # Brownian sum covariance min(i,j) Q plus independent opening error.
    t = np.arange(len(residual))
    var, rot = np.linalg.eigh(np.minimum.outer(t, t))
    noise, basis = np.linalg.eigh(Q)
    denom = 3 + var[:, None] * noise
    out = read.test(np.sum((rot.T @ residual @ basis) ** 2 / denom), residual.size)
    out["reject"] = out["tail"] < ALPHA
    return out


def score(h, t):
    mesh, _, _, a, _, x = read.arrangements(h, t["lab"])
    c = read.circuits(mesh)[1]
    kind, rank, val, p = list(read.bands(c))[-1]
    if kind != "weighted" or rank != 5:
        raise ValueError("projection")
    j = (x - a) @ p
    y = ((t["lo"] + t["hi"]) / 2) @ p
    signal, Q = measured(t, c, p)
    model = forecasts(j, signal, val / 9)
    pred = model["measured"]
    f = read.drive(j)
    out = dict(
        writes=len(j),
        intervals=len(j) - 1,
        rms={
            k: float(np.sqrt(np.mean((v[1:] - y[1:]) ** 2))) for k, v in model.items()
        },
        calibrated=absolute(y - pred, Q),
        surface=contrast(y, remove(pred, f, val / 9)),
        linear=contrast(y, remove(pred, f, 0)),
        transfer=contrast(y - model["transfer"], pred - model["transfer"]),
        free_wave=read.cover(y, f, alpha=ALPHA),
    )
    return out


def report():
    fresh = settle.verified(settle.FUTURE, settle.RESERVED, settle.reserve_pin())
    return {k: score(h, t) for k, h, t in chain(settle.records(), fresh)}


if __name__ == "__main__":
    print(json.dumps(report(), indent=2, allow_nan=False))
