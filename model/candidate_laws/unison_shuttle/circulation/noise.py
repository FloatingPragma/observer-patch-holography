"""After-the-fact simulation audit on the ordinary run. Requires the raw seed.

This diagnosis is outside the receiver's evidence. The whitened path is a
subspace of the full score, so the two tests must never be pooled.
"""

import json
from pathlib import Path

import numpy as np
from scipy.stats import chi2

from ...unison_loom import balance
from .. import records

HERE = Path(__file__).parent
KEY = "shuttle/L1-4912/quiet"
PIN = "f4769200b66a07e55e9062dea42d56ff130cb88f170ba048eea7bd2c162120f7"


def raw(info, tape):
    """Regenerate only the meter errors in their original stream order."""
    generator = np.random.default_rng(4912)
    loads = np.array([0, 1, 1, 1, 1, 1, 2])[generator.integers(7, size=80)]
    np.testing.assert_array_equal(loads, info["initial_loads"])
    np.testing.assert_array_equal(generator.permutation(80), info["ballots"])
    T = info["passes"]
    offers, loops, closes = [], [], []
    for _ in range(T):
        offers.append(generator.normal(size=(2, 120)) * np.sqrt(6))
        loops.append(generator.normal(size=(42, 4)) / np.sqrt(1 / 3))
        closes.append(generator.normal(size=120) / np.sqrt(1 / 3))
    offers, loops, closes = map(np.array, (offers, loops, closes))
    means = offers.mean(1)
    # These checks cancel the common electric signal. No link arithmetic
    # or inferred trajectory is needed to synchronize the streams.
    np.testing.assert_allclose(
        offers[:, 0] - offers[:, 1], tape["lo"] - tape["hi"], rtol=0, atol=1.0e-12
    )
    np.testing.assert_array_equal(offers[0], [tape["lo"][0], tape["hi"][0]])
    np.testing.assert_allclose(
        closes[:-1] - means[1:],
        tape["close"][:-1] - (tape["lo"][1:] + tape["hi"][1:]) / 2,
        rtol=0,
        atol=1.0e-12,
    )
    return np.vstack([means[1:], closes[-1]]), (
        2 * loops[:, :, 1] - 3 * loops[:, :, 3]
    ) / 5


def summary(x):
    q = float(np.sum(x * x))
    n = x.size
    p = 2 * min(chi2.cdf(q, n), chi2.sf(q, n))
    return dict(df=n, chi2=q, two_sided=float(p))


def audit():
    root = HERE / "sample"
    assert records.booking.digest(root / "manifest.json") == PIN
    pin = json.loads((root / "manifest.json").read_bytes())["cases"][KEY]
    assert pin["raw_swaps"] == []
    info, tape, _, _ = records.receive(root, KEY, pin)
    T = info["passes"]
    D = balance.design(info)[0]
    C = balance.loops(info, D)
    B = 2 * C / abs(C).sum(0)
    high, low = D.argmin(0), D.argmax(0)
    slot = (tape["lab"][:, high] == low[:, None]).argmax(2)
    word = (
        records.sphere._codes(info)
        .reshape(80, T, 3)[high, np.arange(T)[:, None], slot]
        .astype(int)
    )
    f = word // 27 - word // 3 % 3
    route = json.loads((HERE / "route.json").read_bytes())
    edges = records.memory.chart(info)[0].tolist()
    w = np.zeros(120)
    for i, j, r in zip(
        route["path"][:-1], route["path"][1:], route["weights"], strict=True
    ):
        w[edges.index(sorted([i, j]))] = r
    A = np.eye(T) - np.eye(T, k=-1)
    y = np.vstack([(tape["lo"][1:] + tape["hi"][1:]) / 2, tape["close"][-1]])
    z = tape["rate"] @ np.array([0, 0.4, 0, -0.6])
    measured = A @ y - f + z @ B.T
    dy, dz = raw(info, tape)
    error = A @ dy + dz @ B.T
    np.testing.assert_allclose(measured, error, atol=1.0e-10, rtol=0)

    # Cov(vec R) = 3 AA' (x) I + (39/25) I (x) BB'. Whiten in both
    # eigenspaces before separating the path from its orthogonal remainder.
    time, U = np.linalg.eigh(A @ A.T)
    spatial, V = np.linalg.eigh(B @ B.T)
    var = 3 * time[:, None] + (39 / 25) * spatial[None, :]
    assert var.min() > 0
    white = (U.T @ error @ V) / np.sqrt(var)
    path_var = var @ ((V.T @ w) ** 2)
    np.testing.assert_allclose(path_var, 15 * time + 78 / 225, rtol=0, atol=1.0e-12)
    direction = np.sqrt(var / path_var[:, None]) * (V.T @ w)
    np.testing.assert_allclose(np.sum(direction**2, axis=1), 1, rtol=0, atol=1.0e-12)
    projection = (direction * white).sum(1)
    np.testing.assert_allclose(
        projection, (U.T @ measured @ w) / np.sqrt(path_var), atol=1.0e-10, rtol=0
    )
    # Descriptive decomposition of this same low path statistic.
    # The cross term is signed. Only the sum has 76 chi-square degrees.
    m = U.T @ (A @ dy @ w) / np.sqrt(path_var)
    lpart = U.T @ (dz @ B.T @ w) / np.sqrt(path_var)
    np.testing.assert_allclose(m + lpart, projection, rtol=0, atol=1.0e-10)
    decomposition = dict(
        meter=float(m @ m),
        meter_expected=float((15 * time / path_var).sum()),
        loop=float(lpart @ lpart),
        loop_expected=float(((78 / 225) / path_var).sum()),
        cross=float(2 * m @ lpart),
    )
    path = summary(projection)
    result = json.loads((HERE / "result.json").read_bytes())["cases"][KEY]
    np.testing.assert_allclose(
        path["chi2"], result["balance"]["chi2"], atol=1.0e-9, rtol=0
    )
    # One orthogonal Householder reflection per temporal mode, taking
    # the measured path coordinate to column zero.
    normal = direction.copy()
    normal[:, 0] -= 1
    normal /= np.linalg.norm(normal, axis=1, keepdims=True)
    rotated = white - 2 * normal * (normal * white).sum(1, keepdims=True)
    np.testing.assert_allclose(rotated[:, 0], projection, atol=1.0e-11, rtol=0)
    whole, other = summary(white), summary(rotated[:, 1:])
    np.testing.assert_allclose(whole["chi2"], path["chi2"] + other["chi2"])
    return dict(
        case=KEY,
        manifest=PIN,
        simulator_only=True,
        largest_edge_error=float(abs(measured - error).max()),
        path=path,
        path_components=decomposition,
        all_edges=whole,
        orthogonal=other,
        path_meter_noise=summary(dy @ w / np.sqrt(15)),
        path_loop_noise=summary((dz @ B.T @ w) / np.sqrt(78 / 225)),
    )


if __name__ == "__main__":
    print(json.dumps(audit(), indent=1, allow_nan=False))
