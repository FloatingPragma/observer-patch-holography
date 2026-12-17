"""Two reflected electric coincidences distinguish four continuing records."""

import json

import numpy as np
from scipy.sparse.linalg import expm_multiply

from ..baryons.guide import PATH
from ..row_14 import profile
from .frames import admit


def forecast(at_zero, at_two):
    """Predict each offset from two reference stops and the contact order."""
    a, b = at_zero
    c, d = at_two
    return [(a, b), (c, b), (c, d), (a, d)]


def panel(cuts, rows, i, j):
    """The ordered pair of cuts is oriented along the path, in thirds."""
    first, second = cuts[:, i] == -1, cuts[:, j] == 1
    coincidence = rows @ (first & second)
    shuffled = (rows @ first) * (rows @ second)
    _, cells = np.unique(cuts[:, [i, j]], axis=0, return_inverse=True)
    table = np.array([np.bincount(cells.ravel(), weights=r) for r in rows])
    predicted = [0, 2, 2, 0, 0] if i == 2 else [0, 0, 2, 2, 0]
    assert np.max(abs(table - table[predicted])) < 1e-11
    tv = abs(table[2] - table[3 if i == 2 else 4]).sum() / 2
    return coincidence, shuffled, tv


def trial(g, reference, arm, companion):
    launch, phase = profile.line(g, reference, arm, companion)
    layers = profile.source.LAYERS
    assert layers == ((6, 2), (7, 1, 5), (4, 0), (3,))
    cuts = g.data[-1][:, :9]
    v = launch
    rows = []
    for t in range(5):
        # Terminal alternatives only. Propagate the unobserved launch.
        rows.append((abs(v.reshape(-1, 5)) ** 2).sum(axis=1))
        if t < 4:
            v = expm_multiply(-1j * g.generator(layers[t]), v)
    assert np.linalg.norm(v - phase * launch) < 1e-11
    rows = np.asarray(rows)
    assert np.max(abs(rows.sum(axis=1) - 1)) < 1e-11
    for column in cuts.T:
        singles = rows @ (column[:, None] == np.unique(column))
        assert np.max(abs(singles - singles[0])) < 1e-11
    x, u, a = panel(cuts, rows, 2, 4)
    y, v, b = panel(cuts, rows, 3, 5)
    return {
        "rates": np.column_stack([x, y]).tolist(),
        "shuffled": np.column_stack([u, v]).tolist(),
        "tv": [float(a), float(b)],
    }


def report():
    reference = json.loads(profile.METER.read_bytes())
    profile.register(reference)
    versions = admit(PATH)
    assert versions[3] == versions[5] and PATH[3] != PATH[5]
    g = profile.source.guide(False)
    return {
        "manifest": profile.stream.PIN,
        "listeners": [PATH[3], PATH[5]],
        "N": trial(g, reference, "N", 4),
        "P": trial(g, reference, "P", 5),
    }


if __name__ == "__main__":
    print(json.dumps(report(), indent=2))
