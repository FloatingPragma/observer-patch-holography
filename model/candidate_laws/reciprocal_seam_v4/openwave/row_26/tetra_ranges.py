"""A small geodesic ball from a centre and four arrivals, without coordinate fitting."""

import json
from pathlib import Path
from itertools import combinations
import numpy as np

from . import rim_shift as r
from . import rim_refocus as f

OUT = Path(__file__).with_suffix(".json")
U = np.delete(r.DIRECTIONS, 2, 0)
ORDER = [2, 0, 1, 3, 4]
ON = np.ones(4)
T = U.T * np.sqrt(3 / 4)  # orthonormal rows spanning the contrasts
DRIFT = np.array([[1, -1, 0], [0, 1, 2], [2, -1, 1], [-1, 1, 0]], float) / 3


def infer(d, scale):
    """Distances squared with centre first. The projection cancels Euclidean motion."""
    assert np.allclose(d, d.T) and np.allclose(np.diag(d), 0)
    g = (d[0, 1:, None] + d[0, None, 1:] - d[1:, 1:]) / 2
    h = T @ g @ T.T
    assert np.linalg.eigvalsh(h).min() > 0
    z = T @ g @ ON
    w = ON - T.T @ np.linalg.solve(h, z)
    raw = ON @ g @ ON
    residual = w @ g @ w
    return dict(
        raw=float(raw),
        schur=float(residual),
        radius=float(scale),
        weights=w.tolist(),
        scalar=float((27 / 8) * residual / scale**4),
        area_shift=float(-9 * np.pi / 20 * residual),
        projected_min=float(np.linalg.eigvalsh(h).min()),
    )


def chords(x):
    return ((x[:, None] - x) ** 2).sum(2)


def surface(x, k):
    """From an exponential map on a sphere or hyperbolic space, optionally times a line."""
    if k == 0:
        return chords(x)
    norms = np.linalg.norm(x, axis=1)
    u = x / np.where(norms[:, None] == 0, 1, norms[:, None])
    cos, sin, arc = (
        (np.cos, np.sin, np.arcsin) if k == 1 else (np.cosh, np.sinh, np.arcsinh)
    )
    y = sin(norms)[:, None] * u
    w = cos(norms)
    h = chords(y) + k * (w[:, None] - w) ** 2
    return (2 * arc(np.sqrt(h) / 2)) ** 2


def synthetic(radius, mode, k=1, drift=True):
    x = np.vstack([np.zeros(3), radius * U + (radius**2 * DRIFT if drift else 0)])
    if mode == "product":
        d = surface(x[:, :2], k) + chords(x[:, 2:])
    else:
        d = surface(x, k)
    return infer(d, radius)


def from_receipt(program, case, part):
    """Only idle and single-flip readings enter. Subtract the two measured offsets."""
    row = program["settings"][case]
    start = part * 5
    idle = np.array(row["idle"])[start : start + 5]
    flip = np.array(row["flip"])[start : start + 5]
    w = ((1 - flip / idle[:, None]) / 2)[ORDER]
    assert abs(w.sum(1) - 1).max() < 1e-10
    q = w @ r.D2 @ w.T
    self_ = q.diagonal().copy()
    d = q - (self_[:, None] + self_[None, :]) / 2
    s = infer(d, 0.02 * (part + 1))
    s.update(
        self_max=float(abs(self_).max()),
        squares=[float(d[i, j]) for i, j in combinations(range(5), 2)],
    )
    return s


def extrapolate(a, b):
    assert a["radius"] * 2 == b["radius"]
    return 2 * a["scalar"] - b["scalar"]


def tolerance(radius, eps):
    denom = 4 * radius**2 / 3 - 6 * eps
    assert denom > 0
    return (22 * eps + 144 * eps**2 / denom) * 27 / 8 / radius**4


def report():
    receipt = json.loads(f.OUT.read_bytes())
    records = []
    for name, program in receipt["programs"].items():
        for j, p in enumerate(f.DIALS):
            records.append(
                dict(
                    preparation=name,
                    odd=p,
                    surveys=[from_receipt(program, j, i) for i in (0, 1)],
                )
            )
    checks = []
    for mode, k, truth in [
        ("space", 0, 0),
        ("space", 1, 6),
        ("space", -1, -6),
        ("product", 1, 2),
        ("product", -1, -2),
    ]:
        y = [synthetic(t, mode, k) for t in (0.02, 0.04)]
        checks.append(
            dict(
                geometry=mode,
                section=k,
                scalar=truth,
                inner=y[0],
                outer=y[1],
                combined=extrapolate(*y),
            )
        )
    return dict(
        manifest_sha256=receipt["manifest_sha256"],
        scope="Squared range test. Terminal colour readings and separately supplied geodesic controls.",
        order=ORDER,
        ranges=records,
        controls=checks,
        scalar_error_for_regular_flat=[
            dict(radius=t, error=e, bound=tolerance(t, e))
            for t in (0.02, 0.04)
            for e in (3.4e-5, 1e-8)
        ],
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=2, allow_nan=False))
