"""Five position records on one released copy after the surface window.

A terminal clock comparison and two different interventions are separate
questions. The future comparison includes every five-position word.
"""

import json
from itertools import product
from math import sqrt

import numpy as np

from . import axis_bulk as b
from . import axis_words as w


def paths():
    return np.array(list(product(range(7), repeat=5)))


def bins(points):
    # Normalize determinants by the one measured triad. The displacement
    # coordinates in that basis are integers. Every determinant is checked.
    x = np.array(points)
    base = np.stack((x[1] - x[0], x[2] - x[1], x[4] - x[3]))
    det = abs(np.linalg.det(base))
    lattice = (x - x[0]) @ np.linalg.inv(base)
    np.testing.assert_allclose(lattice, np.rint(lattice), atol=1e-12)
    loc = np.rint(lattice).astype(int)[paths()]
    delta = loc[:, 1:] - loc[:, :1]
    dt = np.arange(1, 5)[None, :, None] + np.zeros_like(delta[:, :, :1])
    vol = abs(np.linalg.det(np.concatenate((delta, dt), axis=2)))
    np.testing.assert_allclose(vol, np.rint(vol), atol=1e-12)
    return np.rint(vol).astype(int), float(det * 3 / 24)


def spatial_bins(points):
    """Three-volume of the set of five detections, in measured tetrahedra."""
    x = np.asarray(points)
    unit = abs(np.linalg.det([x[1] - x[0], x[2] - x[1], x[4] - x[3]])) / 6
    codes = np.bitwise_or.reduce(1 << paths(), axis=1)
    sizes = np.zeros(128)
    for mask in np.unique(codes):
        p = x[(mask & (1 << np.arange(7))) != 0]
        if np.linalg.matrix_rank(p - p[0], tol=1e-10) == 3:
            sizes[mask] = b.ConvexHull(p).volume / unit
    np.testing.assert_allclose(sizes, np.rint(sizes), atol=1e-12)
    return np.rint(sizes[codes]).astype(int), float(unit)


def path_effects():
    # At each projected endpoint there are twenty allowed residual words.
    # Preserve all their interference through the next propagation.
    _, _, start, seats = w.apparatus()
    loc = np.stack([np.flatnonzero(mask) for mask in (seats == 1).T])
    u = w.calibrated_period()
    first = np.linalg.matrix_power(u, 19) @ start
    a = first[loc]
    blocks = u[loc[None, :, :, None], loc[:, None, None, :]]
    for _ in range(4):
        a = (blocks[None] @ a.reshape(-1, 7, 1, 20, 20)).reshape(-1, 20, 20)
    row = a.conj().transpose(0, 2, 1) @ a
    np.testing.assert_allclose(row.sum(axis=0), np.eye(20), rtol=0, atol=1e-12)
    return row


def disturbed(home):
    # If the early trits were actually measured on this copy, propagate
    # all 729 branches to write 57, then ask which holder has the visitor.
    _, _, start, seats = w.apparatus()
    u = w.calibrated_period()
    a = start[None]
    gate = np.linalg.matrix_power(u, w.GAP)
    for _ in range(6):
        v = gate @ a
        a = np.stack(
            [v * (seats[:, home] == l)[None, :, None] for l in w.LETTERS], 1
        ).reshape(-1, 140, 20)
    a = u @ a
    return np.stack(
        [
            x.conj().transpose(0, 2, 1) @ x
            for x in [a[:, mask] for mask in (seats == 1).T]
        ],
        1,
    )


def moments(p, points, indices, unit):
    y = np.bincount(indices, p)
    # No threshold on small probabilities: all paths in a geometric
    # class enter its sum, including classes of exactly zero determinant.
    h = np.arange(len(y))
    idx = paths()
    sites = np.stack([np.bincount(ix, p, minlength=7) for ix in idx.T])
    pos = sites @ points
    return {
        "volume_distribution": y.tolist(),
        "nonzero_probability": float(sum(y[1:])),
        "mean_volume": float(unit * (y @ h)),
        "rms_volume": float(unit * sqrt(y @ (h * h))),
        "site_marginals": sites.tolist(),
        "mean_velocities": (np.diff(pos, axis=0) / 3).tolist(),
    }


def forecast():
    data = json.loads(b.INPUT.read_bytes())
    report, tables = b.compare(data)
    path = path_effects()
    panels = []
    combined = []
    for team, (info, frame) in enumerate(zip(tables, report["panels"], strict=True)):
        points = np.array(frame["ruler"]["points"])
        ids, unit = bins(points)
        hulls, spatial_unit = spatial_bins(points)
        existing = disturbed(w.HOMES[team])
        pooled = existing.sum(axis=0)
        np.testing.assert_allclose(pooled.sum(axis=0), np.eye(20), atol=1e-12)
        section = {}
        words = []
        for key, tab in info.items():
            y = b.mean(path, tab)
            assert y.min() > -1e-8 and abs(y.sum() - 1) < 1e-10
            words.append(y)
            row = moments(y, points, ids, unit)
            hull = np.bincount(hulls, y)
            row["spatial_distribution"] = hull.tolist()
            row["noncoplanar_probability"] = float(hull[1:].sum())
            row["mean_spatial_volume"] = float(
                spatial_unit * (hull @ np.arange(len(hull)))
            )
            early = b.mean(pooled, tab)
            fresh = np.array(row["site_marginals"][0])
            row["after_six_local_measurements"] = early.tolist()
            row["monitoring_total_variation"] = float(np.sum(abs(early - fresh)) / 2)
            data_at_57 = frame["predictions"][key]["unmonitored"][-5]
            np.testing.assert_allclose(fresh, data_at_57, atol=1e-12)
            section[key] = row
        combined.append(np.array(words))
        panels.append(
            {
                "home": frame["observer"],
                "unit": unit,
                "spatial_unit": spatial_unit,
                "forecasts": section,
            }
        )
    return {
        "source": report["source"],
        "scope": "2b. Comparison over 5 terminal position readings on one fresh trial, without measuring locations at intervening stops. The early six-reading survey and monitoring control use separate matched trials. The spatial hull uses the five detections on the end ruler. Their spacetime simplex also uses the local write count.",
        "input_sha256": w.registration.digest(b.INPUT),
        "stops": b.MARKS,
        "outcomes": len(path),
        "largest_receiver_difference_tv": float(
            np.max(np.sum(abs(combined[0] - combined[1]), axis=1)) / 2
        ),
        "panels": panels,
    }


if __name__ == "__main__":
    print(json.dumps(forecast(), indent=1, allow_nan=False))
