"""Can the conserved price of two isolated halves transfer to the whole guide?"""

from hashlib import sha256
from itertools import permutations
import json
from pathlib import Path

import numpy as np

from . import escape as e
from .reader import measure

UNIT = 10**13
G = np.pi / 4
LAYERS = ((8, 4, 0), (9, 3, 7, 1), (6, 10, 2), (5,))
# Native lexical order. The three positive ranks carry one alternating tensor.
WORDS = np.array(sorted(set(permutations((0, 1, 1, 1, 4, 5)))))
CHARGE = np.array([0, 1, 1, 1, 0, -3])
SQUARES = np.sum(np.cumsum(CHARGE[WORDS], axis=1) ** 2, axis=1)


def half(left):
    """Isolate six holders. Keep electric exposure even on the idle last visit."""
    eye = np.eye(len(WORDS))
    ids = {tuple(row): k for k, row in enumerate(WORDS)}
    u = eye
    d = np.zeros_like(eye, dtype=complex)
    for links in LAYERS:
        h = np.diag(SQUARES / 108)
        for j in links:
            b = j if left else j - 6
            if not 0 <= b < 5:
                continue
            ix = np.arange(6)
            ix[b : b + 2] = ix[b : b + 2][::-1]
            swap = eye[[ids[tuple(row)] for row in WORDS[:, ix]]]
            swap[(WORDS[:, b] == 1) & (WORDS[:, b + 1] == 1)] *= -1
            h += G * (eye - swap)
        d += u.conj().T @ h @ u
        w, v = np.linalg.eigh(h)
        u = ((v * np.exp(-1j * w)) @ v.T) @ u
    z, v = np.linalg.eig(u)
    spacing = float(np.min(abs(z[:, None] - z) + eye))
    assert spacing > 0.00068
    np.testing.assert_allclose(v.conj().T @ v, eye, atol=1e-10, rtol=0)
    prices = np.diag(v.conj().T @ d @ v).real
    f = (v * prices) @ v.conj().T
    np.testing.assert_allclose(f @ u, u @ f, atol=1e-10, rtol=0)
    ix = np.flatnonzero((WORDS[:, 5 if left else 0] == 0) & (SQUARES == 6))
    assert len(ix) == 4
    return (
        u,
        f,
        ix,
        dict(
            spacing=spacing,
            least=float(prices.min()),
            greatest=float(prices.max()),
            mean=float(prices.mean()),
        ),
    )


def bridge():
    """Fourth visit relative to electric waiting, compressed to the two halves."""
    a, b = WORDS[:, 5, None], WORDS[:, 0][None, :]
    d = (CHARGE[a] - CHARGE[b]) ** 2 / 216
    w = np.hypot(G, d)
    r = np.exp(-1j * (G + d)) * (np.cos(w) + 1j * d * np.sin(w) / w)
    r[a == b] = 1
    r[(a == 1) & (b == 1)] = 1 - (1 + 1j) / 3
    return r.ravel()


def frames():
    a, p, i, left = half(True)
    b, q, j, right = half(False)
    eye = np.eye(len(WORDS))
    y = np.kron(eye[:, i], eye[:, j])
    z = (np.kron(p[:, i], eye[:, j]) + np.kron(eye[:, i], q[:, j])) / 10 - y
    off = np.kron(a[:, i], b[:, j])
    joined = bridge()[:, None] * off
    # For both readings the other cross term is y† U z = z† Uoff y.
    # U and Uoff have identical rows on the double vacancy.
    cross = z.conj().T @ off
    x = 10 * (z.conj().T @ joined - cross)
    return y, z, cross, x, (left, right)


def readings(y, z, cross, x, m):
    """Unconditional joint probabilities, including all missed split attempts."""
    avg = (y.T @ y + z.conj().T @ z) / 4
    ops = [y.T @ y]
    for h in (cross + x / 10, cross):
        imag = (h - h.conj().T) / (2j)
        ops.extend([avg - imag / 2, avg + imag / 2])
    return np.rint(UNIT * measure(m.conj().T @ np.stack(ops) @ m)).astype(int).tolist()


def read(mounted=False):
    source = Path(e.__file__).with_suffix(".json").read_bytes()
    raw = json.loads(source)
    chart = e.m.route(12, mounted)
    assert all(raw[k] == v for k, v in chart.items())
    assert raw["manifest"] == e.m.source(mounted)[0]["manifest_sha256"]
    assert chart["layers"] == list(map(list, LAYERS))
    y, z, cross, x, halves = frames()
    row = next(v for v in raw["release"] if v["count"] == 20)
    m = e.decode(row["fragment_block"])
    assert m.shape == (16, 6)
    cost = 10 * (np.eye(16) + y.T @ z)
    return dict(
        **chart,
        manifest=raw["manifest"],
        escape_sha256=sha256(source).hexdigest(),
        halves=list(halves),
        count=20,
        guarded_mean_range=np.linalg.eigvalsh(cost)[[0, -1]].tolist(),
        least_sharp_contrast=float(min(-np.diag(x).imag)),
        unit=UNIT,
        banks=["split", "after_plus", "after_minus", "before_plus", "before_minus"],
        rates=readings(y, z, cross, x, m),
        disconnected=readings(y, z, cross, x * 0, m),
    )


if __name__ == "__main__":
    e.cli(read, __file__)
