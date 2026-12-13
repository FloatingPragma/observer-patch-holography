"""All-age bounds from visit signs, reflected waves and a separated control."""

from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from scipy.sparse import csr_matrix, eye

from . import walls as w

G = np.pi / 4
SWEEPS = 32
WEIGHT = 299
EPS = 0.051
ETA = 0.25
LOW = 0.065


def inputs():
    gradient = np.exp(1j * np.outer(w.kick.address()[0], w.KICKS))
    separated = w.path.separated()[:, None] * gradient
    other = separated * (-1.0) ** (w.X + w.Y)[:, None]
    return np.column_stack([w.launch(), separated, other])


def bonds(n):
    """Each ordered pair with upper at j and hole to its right, and its exchange."""
    x, y = w.path.coordinates(2, n)
    for j in range(n - 1):
        a = np.flatnonzero(((x == j) & (y != j + 1)) | (y == j))
        yield a, a + np.where(x[a] == j, 1, j)


def operators(n):
    """H and the end-corrected invariant Q just before the odd layer."""
    size = n * (n - 1) // 2
    one = eye(size, format="csr")
    signs = []
    for a, b in bonds(n):
        rows = np.arange(len(a))
        diff = csr_matrix(
            (np.tile([1, -1], len(a)), (rows.repeat(2), np.stack([a, b], 1).ravel())),
            shape=(len(a), size),
        )
        signs.append(diff.T @ diff)
    q = signs[0] + signs[-1]
    for j in range(1, n - 1, 2):
        turn = one - (1 + 1j) / 2 * signs[j]
        q = q + signs[j] + turn.conj().T @ (signs[j - 1] + signs[j + 1]) @ turn
    return sum(signs), q


def compact(h, a, v):
    m, _ = w.modes()
    c = m.conj().T @ v
    radius = np.linalg.norm(v - m @ c, axis=0) + w.PREPARATION + 1e-5
    y = a @ m
    gram = y.conj().T @ (h @ y - 4 * y)
    mid = 4 + gram.diagonal().real @ abs(c) ** 2
    np.fill_diagonal(gram, 0)
    off = (abs(c) * (abs(gram) @ abs(c))).sum(0)
    error = off + 4 * radius * (2 + radius) + 1e-5
    return dict(
        radius=radius.tolist(),
        off_diagonal=off.tolist(),
        floor=(G * (mid - error)).tolist(),
        ceiling=(G * (mid + error)).tolist(),
    )


def split(q, a, b, v):
    y = a @ v
    z = y - q @ y / WEIGHT
    first = (1 + (y.conj() * z).sum(0).real) / 2
    second = (1 + np.linalg.norm(z, axis=0) ** 2) / 2
    miss = np.linalg.norm(b @ y - v, axis=0) ** 2 / 4
    err = np.linalg.norm(q @ y - 8 * y, axis=0)
    mean = (y.conj() * (q @ y)).sum(0).real
    cost = ETA + np.sqrt((2 + np.sqrt(2)) * (8 + ETA)) * (np.sqrt(EPS) + EPS)
    return dict(
        return_minus=miss.tolist(),
        one_plus=first.tolist(),
        two_plus=second.tolist(),
        q=mean.tolist(),
        distance_from_eight=err.tolist(),
        high_floor=float(G * (8 - cost)),
        changed_ceiling=float(G * LOW / (2 - np.sqrt(2))),
    )


def raw(wire, start):
    """Mean over a window of unaligned visits, measured on separate copies."""
    x = start.copy()
    for layer in reversed(w.prefix(wire["priorities"])):
        w.turns(x, layer, inverse=True)
    pairs = list(bonds(w.N))
    series = []
    for _ in range(SWEEPS):
        total = np.zeros(x.shape[1])
        for layer in wire["layers"]:
            for j in layer:
                a, b = pairs[j]
                total += np.sum(abs(x[a] - x[b]) ** 2, axis=0)
            w.turns(x, layer)
        series.append(G * total)
    return dict(
        first=series[0].tolist(),
        last=series[-1].tolist(),
        average=np.mean(series, axis=0).tolist(),
        close=((w.Y - w.X <= 4) @ abs(x) ** 2).tolist(),
    )


def read(mounted=False):
    src = Path(w.__file__).with_suffix(".json").read_bytes()
    wire = w.path.step.wire(mounted)
    assert json.loads(src)["manifest_sha256"] == wire["manifest_sha256"]
    v = inputs()
    a, b = [w.kick.layer(w.N, j) for j in (0, 1)]
    h, q = operators(w.N)
    return dict(
        release=wire["release"],
        manifest_sha256=wire["manifest_sha256"],
        walls_sha256=sha256(src).hexdigest(),
        kicks=list(w.KICKS),
        families=["compact", "separated", "separated staggered"],
        sweeps=SWEEPS,
        compact=compact(h, a, v[:, :3]),
        split=split(q, a, b, v[:, 3:]),
        raw=raw(wire, v),
    )


if __name__ == "__main__":
    w.cli(read, __file__)
