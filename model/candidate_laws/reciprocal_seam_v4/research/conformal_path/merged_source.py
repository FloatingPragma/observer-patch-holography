"""Generate phase responses on the archived enrollment. Requires the Level 8 drive."""

import json
from math import sqrt

import numpy as np
from scipy import sparse as sp

from .merged_chart import block, board
from .merged_sky import gains, taps


def aperture(chart, coords, labels, radius):
    """Two spatial derivatives of a Gaussian on unmerged corner coordinates."""
    x = coords / radius
    norm2 = (x**2).sum(axis=1)
    active = norm2 <= 25 + 1e-10
    if np.any(chart.sizes[labels[active]] != 6):
        raise ValueError("Keep the support away from the cone tips")
    x = x[active]
    g = np.exp(-norm2[active] / 2)[:, None]
    values = (x - (x * g).sum(axis=0) / g.sum()) * g
    y = chart.cell[labels[active]]
    uy, i = np.unique(y, return_inverse=True)
    z = np.zeros((len(uy), 2))
    np.add.at(z, i, values)
    z /= np.sqrt(chart.area[uy, None])
    w, v = np.linalg.eigh(z.T @ z)
    if w.min() <= 1e-10:
        raise ValueError("Apertures indistinguishable")
    return uy, z @ ((v / np.sqrt(w)) @ v.T)


def instruments(chart, blocks, radius):
    rows = []
    cols = []
    vals = []
    for j, (labels, coords, _) in enumerate(blocks):
        v, u = aperture(chart, coords, labels, radius)
        rows.append(np.repeat(v, 2))
        cols.append(np.tile([2 * j, 2 * j + 1], len(v)))
        vals.append(u.ravel())
    aperture_rows = sp.csr_matrix(
        (np.concatenate(vals), (np.concatenate(cols), np.concatenate(rows))),
        shape=(2 * len(blocks), len(chart.area)),
    )
    gram = (aperture_rows @ aperture_rows.T).toarray()
    if np.max(abs(gram - np.eye(len(gram)))) > 1e-10:
        raise ValueError("Overlapping physical apertures at calibration")
    return aperture_rows


def recurrence(chart, apertures, sources, horizon):
    """Inner products of each reading with propagated sources."""
    x = apertures.T @ sources
    y = x.copy()
    # T_0=I, T_1=I-M/18. Evolve all the way to the requested horizon.
    for n in range(horizon + 1):
        yield apertures @ y
        if n == 0:
            y = x - chart.matrix @ x / 18
        else:
            x, y = y, 2 * y - x - chart.matrix @ y / 9


def sample(chart, blocks, r):
    apertures = instruments(chart, blocks, r)
    g = gains()
    offsets = abs(taps(r))
    held_offset = np.repeat(offsets, 2)
    horizon = 12 * r
    training = []
    contributions = np.zeros((40, 3))
    for j, c in enumerate(recurrence(chart, apertures, g, horizon)):
        training.append(np.diag(g[:, :2].T @ c[:, :2]).round(13).tolist())
        keep = held_offset == j
        contributions[keep] = g[keep, 2:] * c[keep, 2:]
    sign = np.ones(40)
    sign[:20] = -1
    return {
        "radius": r,
        "training": training,
        "held": {
            "electric": contributions.sum(axis=0).round(13).tolist(),
            "reversed_direction": (sign @ contributions).round(13).tolist(),
        },
    }


def prepare():
    level = 8
    chart = board(level)
    blocks = [block(chart, level, i) for i in range(20)]
    if 5 * 12 >= 2**level * sqrt(3) / 6:
        raise ValueError("Disk exceeds the base triangle")
    return {
        "scope": "Fresh wave comparisons on fixed wiring. All twenty station pairs use the same reference and step. Each held reading uses all mixed terms. Training columns are disjoint sets of apertures.",
        "chart": chart.summary,
        "stations": [i for _, _, i in blocks],
        "runs": [sample(chart, blocks, r) for r in (4, 8, 12)],
    }


if __name__ == "__main__":
    print(json.dumps(prepare(), indent=2))
