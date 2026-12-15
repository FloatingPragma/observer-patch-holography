"""Terminal price for shape-free, separated alternating screened quartets."""

from itertools import combinations
from pathlib import Path
import json
import numpy as np
from scipy.sparse import csr_matrix

OUT = Path(__file__).with_suffix(".json")
UNIT = 10**6
G = 112199  # floor(pi * UNIT / 28)


def shapes(span=24):
    """Place the leftmost charge at 0. Fourth coordinate is the lower's rank."""
    x = np.repeat(
        np.array([(0, *s) for s in combinations(range(1, span + 1), 3)]), 4, axis=0
    )
    k = np.arange(len(x)) % 4
    q = np.ones_like(x)
    q[np.arange(len(x)), k] = -3
    field = (np.diff(x, axis=1) * q.cumsum(axis=1)[:, :3] ** 2).sum(1)
    scale = (span + 1) ** np.arange(3, -1, -1)
    keys = 4 * (x @ scale) + k
    inside = np.zeros(len(x), int)
    outside = np.zeros(len(x), int)
    rows, cols = [], []
    for j in range(4):
        if j < 3:
            touch = x[:, j + 1] == x[:, j] + 1
            inside += touch & (k != j) & (k != j + 1)
            lo = np.flatnonzero(touch & (k == j))
            rows.extend(lo)
            cols.extend(lo + 1)
            move = ~touch
        else:
            outside += 2 * (x[:, 3] == span)
            move = x[:, 3] < span
        i = np.flatnonzero(move)
        rows.extend(i)
        cols.extend(
            keys.searchsorted(keys[i] + 4 * (scale[j] - (sum(scale) if not j else 0)))
        )
    h = csr_matrix((np.ones(len(rows), int), (rows, cols)), shape=(len(x), len(x)))
    h += h.T
    diag = np.asarray(h.sum(axis=1)).ravel() + 2 * inside
    return x, field, h, diag, outside


def exact_data():
    x, field, adj, diag, outside = shapes(24)
    # Find a positive integer vector for the lower comparison.
    d = field * UNIT + 108 * (G * diag - 188294)
    w = 108 * G
    u = np.full(len(x), 10**9, dtype=np.int64)
    assert 0 < d.min() <= d.max() < 4 * 10**8
    assert (adj @ np.ones(len(x), int)).max() <= 8
    for _ in range(500):
        assert 0 < u.min() <= u.max() < 4 * 10**9
        u = (w * (adj @ u) + d - 1) // d
    assert 0 < u.min() <= u.max() < 4 * 10**9
    assert np.all(d * u >= w * (adj @ u))

    # Evaluate the shape with both missing flank contacts restored.
    def dot(z):
        return sum(int(i) * int(j) for i, j in zip(u, z, strict=True))

    norm = dot(u)
    kin = dot((diag + outside) * u - adj @ u)
    charge = dot(field * u)
    penalty = dot((diag - np.asarray(adj.sum(axis=1)).ravel()) * u)
    assert charge * UNIT + 108 * (G + 1) * kin < 108 * 188296 * norm
    assert G * penalty > 16100 * norm
    return (
        u,
        x,
        dict(
            span=24,
            size=len(x),
            norm=norm,
            field=charge,
            exchange=kin,
            adjacent=penalty,
        ),
    )


def report():
    from . import neutral_reach as n

    holders, _ = n.chart()
    _, _, data = exact_data()
    return dict(
        manifest=json.loads(n.f.OUT.read_bytes())["manifest"],
        certificate=data,
        regions=[
            [a, b, holders[a], holders[b]]
            for a, b in ((1, 69), (71, 151), (152, 387), (388, 454))
        ],
        microprice_lower=376588,
        microprice_upper=379430,
        symmetric_upper=347230,
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")
