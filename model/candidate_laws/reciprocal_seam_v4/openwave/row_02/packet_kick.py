"""Impulse response and phase curvature on the same moving neutral pair."""

from hashlib import sha256
import json
from math import asin, sqrt
import os
from pathlib import Path

import numpy as np
from scipy.sparse import csr_matrix

from ...research.free_records.box import cli
from ..rest_reference import packet_clock as meter
from ..rest_reference import passage as p

END = 36
K = 0.06
PRIMARY = 32
RATE_ERROR = 1e-7
MEAN_ERROR = 1e-6


def address(n=p.N):
    x, y = p.coordinates(2, n)
    return (x + y) / 4 - n / 4, y - x <= 4


def layer(n, parity, free=False):
    """Exact disjoint two-rank exchange, retaining the adjacent-contact phase."""
    x, y = p.coordinates(2, n)
    index = np.arange(len(x))
    left = x + np.where(x % 2 == parity, 1, -1)
    right = y + np.where(y % 2 == parity, 1, -1)
    both = left == y
    a = np.where((left >= 0) & ~both, left, x)
    b = np.where((right < n) & ~both, right, y)
    p1 = (a != x) * (1 + 1j) / 2
    p2 = (b != y) * (1 + 1j) / 2
    same = (1 - p1) * (1 - p2)
    if free:
        same[both] = -1j
    weights = np.concatenate((same, p1 * (1 - p2), (1 - p1) * p2, p1 * p2))
    cols = np.concatenate(
        [j * (j - 1) // 2 + i for i, j in ((x, y), (a, y), (x, b), (a, b))]
    )
    matrix = csr_matrix((weights, (np.tile(index, 4), cols)), shape=(len(x), len(x)))
    matrix.eliminate_zeros()
    return matrix


def train(v, pad=0, free=False):
    """Aligned ends. Padding extends the same two-site translation convention."""
    assert pad % 2 == 0
    n = p.N + 2 * pad
    a, b = [layer(n, h, free) for h in (0, 1)]
    x, y = p.coordinates(2)
    ids = (y + pad) * (y + pad - 1) // 2 + (x + pad)
    r = np.zeros((n * (n - 1) // 2, v.shape[1]), complex)
    r[ids] = v
    for _ in range(END):
        r = b @ (a @ r)
        yield r


def measure(v, y):
    """Same four phase settings and bounded address scores as packet_clock."""
    u = p.unit(np.ones_like(v))
    w = (v / u).conj() / meter.SCALE
    assert abs(w).max() <= 1
    sizes, scores = [], []
    for phase in p.PHASES:
        norm = float(np.linalg.norm(u + phase * v) ** 2)
        freq = abs(u + phase * y) ** 2 / norm
        assert abs(freq.sum() - 1) < 1e-12
        sizes.append(norm)
        scores.append(meter.pair(w @ freq))
    z = meter.decode(sizes, scores)
    assert abs(z - np.vdot(v, y)) < 2e-13
    return z, dict(sizes=sizes, scores=scores)


def translate(v):
    """Interfere with a two-address shift. Any wraparound output scores zero."""
    x, y = p.coordinates(2)
    take = y < p.N - 2
    x, y = x[take], y[take]
    a, b = v[take], v[(y + 2) * (y + 1) // 2 + x + 2]
    counts = [
        [float(np.sum(abs(a + sign * t * b) ** 2) / 4) for sign in (1, -1)]
        for t in (1, -1j)
    ]
    z = complex(*(u - w for u, w in counts))
    assert abs(z - np.vdot(a, b)) < 1e-12
    return counts, z


def infer(n, k, x, z):
    drift = float((x[1] - x[2]) / (2 * n * k))
    angle = float(-np.angle(z[1] * z[2] / z[0] ** 2))
    return drift, angle / (n * k * k)


def experiment(v, k, ldc):
    x, close = address()
    src = v[:, None] * np.exp(1j * np.outer(x, [0, k, -k]))
    rates, z = zip(*(translate(a) for a in src.T), strict=True)
    inferred = [float(np.angle(y / z[0])) for y in z[1:]]
    assert min(map(abs, z)) > 0.99 and np.allclose(
        inferred, [k, -k], atol=1e-12, rtol=0
    )
    pad = 2 * (END + 1)
    size = p.N + 2 * pad
    xx, _ = address(size)
    i, j = p.coordinates(2)
    ids = (j + pad) * (j + pad - 1) // 2 + i + pad
    rows = []
    banks = {}
    for n, (short, long) in enumerate(zip(train(src), train(src, pad), strict=True), 1):
        if n == PRIMARY and k == K:
            for col, y in zip(src.T, short.T, strict=True):
                other = p.flight(col, 2, n, ldc)
                assert np.linalg.norm(other - y) < 1e-11
        pairs = [measure(a, b) for a, b in zip(src.T, short.T, strict=True)]
        z = [a for a, _ in pairs]
        prob = abs(short) ** 2
        shift = x @ prob
        d, h = infer(n, k, shift, z)
        ext = [np.vdot(a, b) for a, b in zip(src.T, long[ids].T, strict=True)]
        de, he = infer(n, k, xx @ (abs(long) ** 2), ext)
        rows.append(
            [n, d, h, float(min(close @ prob)), float(min(map(abs, z))), de, he]
        )
        if n in (1, PRIMARY):
            banks[str(n)] = dict(
                centres=shift.tolist(),
                close=(close @ prob).tolist(),
                clocks=[b for _, b in pairs],
            )
    block = np.array(rows[19:])
    visibility = float(block[:, 4].min())
    delta = 2 * sqrt(2) * meter.SCALE * RATE_ERROR
    k_error = 2 * asin(2 * sqrt(2) * RATE_ERROR / 0.99)
    f = k / (k - k_error)
    return dict(
        k=k,
        translation=list(rates),
        measured_k=inferred,
        k_error=k_error,
        stops=rows if k == K else [rows[PRIMARY - 1]],
        banks=banks,
        phase_radius=float(
            4 * asin(delta / visibility) / (20 * (k - k_error) ** 2)
            + np.max(abs(block[:, 2])) * (f * f - 1)
        ),
        drift_radius=float(
            50 * MEAN_ERROR / (20 * (k - k_error)) + np.max(abs(block[:, 1])) * (f - 1)
        ),
        visibility_floor=visibility,
    )


def read(mounted=False):
    ldc = os.getenv("LDC_ROOT")
    wire = p.step.wire(mounted)
    raw = Path(p.step.__file__).with_suffix(".json").read_bytes()
    chart = json.loads(raw)
    assert all(
        wire[k] == chart[k]
        for k in ("holders", "priorities", "layers", "manifest_sha256")
    )
    v = p.spin(2, 0.5, p.TARGET)[1].sum(1)
    old = Path(meter.__file__).with_suffix(".json").read_bytes()
    record = json.loads(old)
    assert record["manifest_sha256"] == wire["manifest_sha256"]
    trials = [experiment(v, k, ldc) for k in (K, K / 2, 2 * K)]
    zero = trials[0]["banks"]["1"]["clocks"][0]
    assert (
        abs(
            meter.decode(zero["sizes"], zero["scores"])
            - complex(*record["compact"]["return_amplitude"])
        )
        < 1e-12
    )
    x, close = address()
    control = next(
        r for n, r in enumerate(train(v[:, None], free=True), 1) if n == PRIMARY
    )
    return dict(
        manifest_sha256=wire["manifest_sha256"],
        guide_sha256=sha256(raw).hexdigest(),
        target_sha256=sha256(old).hexdigest(),
        counts=len(wire["layers"]),
        primary=PRIMARY,
        extension_pad=2 * (END + 1),
        kick_order=["zero", "positive", "negative"],
        score_error=RATE_ERROR,
        scaled_centre_error=MEAN_ERROR,
        initial_centre=float(x @ abs(v) ** 2),
        initial_close=float(close @ abs(v) ** 2),
        changed_pair_close=float(close @ abs(control[:, 0]) ** 2),
        columns=[
            "sweeps",
            "recoil",
            "phase",
            "min_close",
            "min_visibility",
            "extended_recoil",
            "extended_phase",
        ],
        trials=trials,
        rest_price=None,
    )


if __name__ == "__main__":
    cli(read, __file__)
