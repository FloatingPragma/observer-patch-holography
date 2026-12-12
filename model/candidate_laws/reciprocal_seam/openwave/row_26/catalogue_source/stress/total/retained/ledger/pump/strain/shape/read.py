"""Angular shape from two signed responses and a disjoint detector test."""

from itertools import product
import json
from math import pi, sqrt
from pathlib import Path
import numpy as np
import sympy as sp
from model.candidate_laws.reciprocal_seam.openwave.row_28.record_ball.recovery.ports.cover import (
    read as cover,
)

HERE = Path(__file__).resolve().parent
QUAD = (0, 1, 4, 6, 12)
GAIN = (3 + sqrt(3)) / 25


def signed(panel):
    shot = panel[:, QUAD, :]
    f = shot[:, :, 2] / shot[:, :, 0]
    return f[::2] - f[1::2], shot[:, :, 0]


def weights(panel):
    b = panel[:, QUAD, :]
    Q = sp.Matrix(
        [
            [
                sp.Rational(int(x[2]), int(x[0])) - sp.Rational(int(y[2]), int(y[0]))
                for x, y in zip(a, b, strict=True)
            ]
            for a, b in zip(b[::2], b[1::2], strict=True)
        ]
    )
    o = sp.ones(12, 1)
    w = o - Q * (Q.T * Q).inv() * Q.T * o
    assert (
        Q.T * w == sp.zeros(5, 1)
        and min(w) > sp.Rational(1, 2)
        and max(w) < sp.Rational(13, 10)
    )
    return np.array(w, float).ravel()


def unit(v):
    return v / np.linalg.norm(v, axis=1)[:, None]


def shape(x, w):
    M = np.linalg.inv((x.T * w) @ x)
    for _ in range(60):
        h = np.sqrt(np.sum((x @ M) * x, axis=1))
        M = np.linalg.inv((x.T * (w / h)) @ x)
    L = np.linalg.cholesky(M)
    h = np.linalg.norm(x @ L, axis=1)
    v = unit(x @ L)
    np.testing.assert_allclose((v.T * (w * h)) @ v, np.eye(3), atol=1e-12, rtol=0)
    return v, M / np.linalg.det(M) ** (1 / 3)


def tensor(q):
    # Reconstruct the traceless dyad times the gain in the calibrated output axes.
    a, b, c, d, e = q.T
    x = -(4 * a + 2 * b) / 3
    y = x + 2 * a
    z = y + 2 * b
    return np.array([[x, -c, -d], [-c, y, -e], [-d, -e, z]]).transpose(2, 0, 1)


def register(v, Q):
    # Fit just the remaining orthogonal convention on chart 30.
    axes = np.linalg.eigh(tensor(Q))[1][:, :, -1]
    signs = np.array([(1,) + s for s in product((1, -1), repeat=11)])
    h = np.einsum("ni,kn,nj->kij", v, signs, axes)
    a, s, b = np.linalg.svd(h)
    k = s.sum(axis=1).argmax()
    return v @ (a[k] @ b[k])


def predict(v):
    x, y, z = v.T
    return GAIN * np.column_stack(
        ((y * y - x * x) / 2, (z * z - y * y) / 2, -x * y, -x * z, -y * z)
    )


def areas(v):
    tri = v[np.array(cover.FACES)]
    cosine = np.sum(tri * np.roll(tri, 1, axis=1), axis=(1, 2))
    a = 2 * np.arctan2(abs(np.linalg.det(tri)), 1 + cosine)
    assert abs(a.sum() - 4 * pi) < 1e-11
    return a


def rounded(x):
    return np.round(np.asarray(x), 7).tolist()


def score(held, n, forecast, other):
    # Fixed linear contrast on held counts, condition on all training settings.
    w = 1 / (1 / n[::2] + 1 / n[1::2])
    # Null is any common amplitude multiplying the comparison forecast.
    delta = forecast - other * np.sum(w * forecast * other) / np.sum(w * other**2)
    den = np.sum(w * delta**2)
    s = np.sum(w * delta * held)

    def rms(p):
        return np.sqrt(np.mean((held - p) ** 2))

    return dict(
        rms=rounded(rms(forecast)),
        comparison_rms=rounded(rms(other)),
        position=rounded(s / den),
        axis_hoeffding_exponent=rounded(2 * max(s, 0) ** 2 / den),
        four_way_99_halfwidth=rounded(sqrt(np.log(800) / (2 * den))),
    )


def run():
    H, meta = cover.load()
    assert (
        meta["summary_sha256"]
        == "ade21816781305d10a43fb2dd8923f74f88b32b55ff60aedea5e41bfb796bf6e"
    )
    assert set(QUAD).isdisjoint(cover.BLADES)
    x = np.array(cover.sample(H[30] + H[31])[0], float)
    w = weights(H[30])
    q, n = signed(H[30])
    v, M = shape(x, w)
    forecast = predict(register(v, q))
    # Keeps every cone incidence. Re-register after stretching in detector coordinates.
    warped = unit(x * [2, 1, 1])
    alternatives = {
        "detector_stretch": predict(register(warped, q)),
        "shape_stretch": predict(register(unit(v * [2, 1, 1]), q)),
        "unchanged_axes": predict(register(unit(x), q)),
        "declared_axes": predict(unit(x)),
    }
    y, m = signed(H[31])
    result = {k: score(y, m, forecast, o) for k, o in alternatives.items()}
    for label in ("detector_stretch", "shape_stretch"):
        f = result[label]
        assert (
            f["position"] > f["four_way_99_halfwidth"]
            and f["axis_hoeffding_exponent"] > 10
        )
    for label in ("unchanged_axes", "declared_axes"):
        f = result[label]
        assert abs(f["position"]) < f["four_way_99_halfwidth"]
    return dict(
        **meta,
        run="level202-r7904",
        spin_blades=list(cover.BLADES),
        real_blades=list(QUAD),
        spin_trials=int(H[30:32][:, :, cover.BLADES, 0].sum()),
        train_real=int(n.sum()),
        held_real=int(m.sum()),
        weights=rounded(w),
        metric=rounded(M),
        face_order=[list(a) for a in cover.FACES],
        areas=rounded(areas(v)),
        stretch_areas=rounded(areas(warped)),
        predicted=rounded(forecast),
        alternatives={k: rounded(z) for k, z in alternatives.items()},
        held=rounded(y),
        comparison=result,
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Keep assertions enabled")
    print(json.dumps(run(), indent=2))
