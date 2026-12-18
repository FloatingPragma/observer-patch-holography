"""Lowest-line control for two proposed depth readings on the received graph."""

import json
from pathlib import Path

import numpy as np
from scipy.spatial import cKDTree

from ...chime import conditioning, memory
from .. import observer
from .current import CELL, H, pairing


def odd_triplet(faces, area, F):
    """Use modes to propose the permutation, then verify the map on integer faces."""
    error, perm = cKDTree(F).query(-F)
    if not np.array_equal(perm[perm], np.arange(len(F))) or error.max() > 1e-9:
        raise ValueError("missing inversion")
    if not np.array_equal(area[perm], area):
        raise ValueError("inversion changes area")

    def oriented(rows):
        return sorted(min((i, j, k), (j, k, i), (k, i, j)) for i, j, k in rows)

    if oriented(perm[faces]) != oriented(faces[:, ::-1]):
        raise ValueError("inversion does not reverse all oriented faces")
    G = np.stack([F.T @ ((area * f)[:, None] * F) for f in F.T])
    C = np.stack([F.T @ (pairing(f, faces) @ F) for f in F.T])
    return float(error.max()), float((G**2).sum() / 3), float((C**2).sum() / 3)


def control(log):
    faces = np.asarray(log["faces"])
    area = memory.chart(log)[1]
    k, V, _ = conditioning.modes(log)
    if k[2] - k[0] > 1e-9 or k[3] - k[0] < 1e-6:
        raise ValueError("requires isolated first triplet")
    F = V[:, :3] / np.sqrt(area[:, None])
    error, scalar, curl = odd_triplet(faces, area, F)
    k1 = k[:3].mean()
    theta = 2 * np.arcsin(H * np.sqrt(k1) / 2)
    p2 = H**2 * k1
    # A quiet-control line, with Q=1 in spectral.compare. No fitted amplitudes.
    c1 = np.sqrt(3) * H**2 / (2 * np.sin(theta))
    scale = 4 * c1**2
    return dict(
        homes=len(faces),
        area=float(area.sum()),
        k1=float(k1),
        k_next=float(k[3]),
        two_line=float(2 * theta),
        earliest_fourth=float(4 * theta),
        inversion_error=error,
        uniform_pred=float(scale * 3 / area.sum() * (2 * theta) ** 2),
        uniform_fourth=0,
        triplet_pred=float(scale * ((2 * theta) ** 2 - p2) * scalar),
        triplet_current=float(scale * 2 * curl / (CELL**2 * p2)),
    )


def run():
    rows = []
    for level in range(4):
        log, _, _, rec = observer.receive(level)
        other = observer.receive(level, len(log["faces"]) - 1)[-1]
        if other["active_sha256"] != rec["active_sha256"]:
            raise ValueError("different active records")
        rows.append(dict(active_sha256=rec["active_sha256"], **control(log)))
    return rows


if __name__ == "__main__":
    result = run()
    Path(__file__).with_suffix(".json").write_text(
        json.dumps(result, indent=2, allow_nan=False) + "\n"
    )
    for row in result:
        print(row)
