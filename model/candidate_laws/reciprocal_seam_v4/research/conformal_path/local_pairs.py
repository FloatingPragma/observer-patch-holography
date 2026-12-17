"""Infer a mixed reading from incident phase histories. No chart or position in forecast."""

import json
from math import sqrt
from pathlib import Path

import numpy as np
from scipy.optimize import brentq
from scipy.special import jv, roots_laguerre

HERE = Path(__file__).parent
LINKS = ("AB", "AC", "AD", "BC", "BD")
NAMES = ("A", "B", "C", "D")
RANGES = (2, 4, 6, 8, 12, 16, 24)


def recover(increments):
    """From normalized principal phases f to cosine responses M, for one or two readers."""
    f = np.array(increments, dtype=float)
    if np.max(np.abs(f)) > 2 / sqrt(3) + 1e-6:
        raise ValueError("Bad phase convention")
    single = f.shape[1] == 3
    if not np.allclose(f[0], int(single), rtol=0, atol=1e-9):
        raise ValueError("Initial phase unresolved")
    q = (f + np.vstack((f[0], f[:-1]))) / 2
    h = 9 * (2 * q[:-1] - q[1:] - np.vstack((q[1], q[:-2])))
    if single:
        a, b, c = h.T
        cross = (c - a - b) / 2
        return np.stack((a, cross, cross, b), axis=-1).reshape(-1, 2, 2)
    return h.reshape(-1, 2, 2)


def blur(values, width, lag=0):
    """Binomial clock aperture with a two-sided cut at 32 widths."""
    m = 24 * width**2
    cut = min(32 * width, m)
    if cut + abs(lag) >= len(values):
        raise ValueError("Too few matched writes")
    j = np.arange(1, cut + 1)
    w = np.cumprod((m - j + 1) / (m + j))
    u = np.r_[w[::-1], 1.0, w]
    u /= u.sum()
    return np.einsum("i,ijk->jk", u, values[abs(np.arange(-cut, cut + 1) + lag)])


def frame(h):
    eig, vec = np.linalg.eigh(h)
    if eig[0] <= 0:
        raise ValueError("Two independent readings required")
    return (vec / np.sqrt(eig)) @ vec.T


def mix(a, b, ab, width, lag=0):
    return frame(blur(a, width)) @ blur(ab, width, lag) @ frame(blur(b, width))


def norm_square(z):
    return np.exp(-z) * (1 + (1 - z) ** 2)


def polar(x):
    l, _, r = np.linalg.svd(x)
    return l @ r


def relation(first, second):
    """Relative frame and squared displacement, both in the first observer's axes."""
    p = float(np.sum(first**2) + np.sum(second**2))
    if not 0 < p <= 4 + 1e-8:
        raise ValueError("Inconsistent mixed normalization")
    z = brentq(lambda x: norm_square(x) + norm_square(x / 4) - min(p, 4.0), 0.0, 256.0)
    g = first * np.exp(z / 2)
    h = second * np.exp(z / 8)
    raw_u = (4 * h - g) / 3
    u = polar(raw_u)
    s = 4 / 3 * (h - g) @ u.T
    _, vec = np.linalg.eigh((s + s.T) / 2)
    mat = z * np.outer(vec[:, -1], vec[:, -1])
    error = max(
        np.linalg.norm(first - (np.eye(2) - mat) @ u * np.exp(-z / 2)),
        np.linalg.norm(second - (np.eye(2) - mat / 4) @ u * np.exp(-z / 8)),
    )
    return u, mat, float(error)


def read_link(readings, edge, width):
    a, b = edge
    first, second = [
        mix(readings[a], readings[b], readings[edge], k * width) for k in (1, 2)
    ]
    return relation(first, second)


def displacement(anchor, difference):
    """Invert b v^T + v b^T at a known b, up to the global sign of b."""
    w, v = np.linalg.eigh(anchor)
    if w[-1] <= 1e-8:
        raise ValueError("Anchor displacement unresolved")
    b = v[:, -1] * np.sqrt(w[-1])
    dot = difference @ b
    return (dot - b * ((b @ dot) / (2 * w[-1]))) / w[-1]


def infer(links):
    ab, base, _ = links["AB"]
    ac, c, _ = links["AC"]
    ad, d, _ = links["AD"]
    bc = links["BC"][1]
    bd = links["BD"][1]
    vector = ac.T @ displacement(base, c - d - ab @ (bc - bd) @ ab.T)
    return ac.T @ ad, np.outer(vector, vector)


def kernel(u, s, t):
    """Normalized cosine response for the two incident histories, Gaussian width one."""
    z = np.trace(s)
    if t == 0:
        return np.exp(-z / 2) * (np.eye(2) - s) @ u
    x, w = roots_laguerre(96)
    arg = np.sqrt(2 * z * x)
    tap = x * w * np.cos(t * np.sqrt(x))
    j0 = tap @ jv(0, arg)
    j2 = tap @ jv(2, arg)
    tensor = (j0 + j2) * np.eye(2)
    if z > 0:
        tensor -= 2 * j2 * (s / z)
    return tensor @ u


def stops(r):
    return [0, round(sqrt(6) * r), round(1.5 * sqrt(6) * r)]


def forecast(train, r):
    """Five mixed comparisons enter. The joint CD record is not available here."""
    readings = {name: recover(train[name]) for name in NAMES + LINKS}
    links = {key: read_link(readings, key, r) for key in LINKS}
    u, s = infer(links)
    predictions = [kernel(u, s, n / (sqrt(6) * r)) for n in stops(r)]
    return {
        "width": r,
        "lag": stops(r),
        "anchor_distance": float(np.sqrt(2 * np.trace(links["AB"][1]))),
        "cd_distance": float(np.sqrt(2 * np.trace(s))),
        "frame": u.tolist(),
        "axis_matrix": s.tolist(),
        "max_calibration_residual": max(link[2] for link in links.values()),
        "self_floor": float(
            min(
                np.linalg.eigvalsh(blur(readings[k], q * r))[0]
                for k in NAMES
                for q in (1, 2)
            )
        ),
        "predicted": np.array(predictions).tolist(),
    }


def evaluate(plan, phases):
    r = plan["width"]
    expected = np.array(plan["predicted"])
    c, d, cd = (recover(phases[k]) for k in ("C", "D", "CD"))
    got = np.array([mix(c, d, cd, r, n) for n in plan["lag"]])
    err = np.max(abs(got - expected), axis=(1, 2))
    e, a, ae = (recover(phases[k]) for k in ("E", "A", "AE"))
    near = mix(a, e, ae, r)
    other = mix(a, e, ae, 2 * r)
    correction = polar(other)
    return {
        **plan,
        "measured": got.tolist(),
        "max_errors": err.tolist(),
        "reversed_cd": float(abs(got + expected).max()),
        "no_cross": float(abs(got).max()),
        "ae_aligned_variance": float(4 - 2 * np.trace(near @ correction.T)),
        "ae_unaligned_variance": float(4 - 2 * np.trace(near)),
    }


def report(phases):
    training = {k: phases[k] for k in NAMES + LINKS}
    return [evaluate(forecast(training, r), phases) for r in RANGES]


if __name__ == "__main__":
    data = json.loads((HERE / "local_pair_phases.json").read_bytes())
    print(json.dumps(report(data["increments"]), indent=2))
