"""Simulate registered phase increments. The enrolment is archived, the phase trials are new."""

import json
from itertools import combinations

import numpy as np
from scipy import sparse

from .merged_chart import block, geometry, load
from .merged_source import recurrence

POINTS = {"A": (0, 0), "B": (18, 0), "C": (10, 12), "D": (-9, 9), "E": (3, 0)}
HORIZON = 64 * 24


def locate(chart, peers, level, points):
    # Only this preparation and the independent distance check use the geometry.
    labels, coords, _ = block(chart, level, 0)
    corners = chart.points[: 4**level]
    centres = coords[np.searchsorted(labels, corners)].mean(axis=1)
    cells = chart.cell[corners]
    free = (
        np.all(cells != np.roll(cells, 1, axis=1), axis=1) & chart.member[: len(cells)]
    )
    occupied = np.zeros(len(peers), dtype=bool)
    stations = {}
    for name, xy in points.items():
        good = (
            free
            & ~occupied[: len(cells)]
            & ~np.any(occupied[peers[: len(cells)]], axis=1)
        )
        r = np.where(good, np.sum((centres - xy) ** 2, axis=1), np.inf)
        if not np.isfinite(r.min()):
            raise ValueError("No available triangle")
        x = int(np.argmin(r))
        occupied[np.r_[x, peers[x]]] = True
        stations[name] = {
            "owner": x,
            "peers": peers[x].tolist(),
            "centre": centres[x].tolist(),
            "home_version_at_0": int(chart.hops[x]),
        }
    return stations


def apertures(chart, stations):
    owners = [s["owner"] for s in stations.values()]
    tri = chart.cell[chart.points[owners]]
    if not np.all(tri != np.roll(tri, 1, axis=1)):
        raise ValueError("Three separate corners required")
    x = tri[:, :2].ravel()
    y = tri[:, 1:].ravel()
    rows = np.arange(len(x))
    return sparse.csr_matrix(
        (
            np.r_[1 / np.sqrt(chart.area[x]), -1 / np.sqrt(chart.area[y])],
            (np.tile(rows, 2), np.r_[x, y]),
        ),
        shape=(len(x), len(chart.area)),
    )


def phases(h, diagonal):
    """Integrate response to the phase increment f(n) with Q(0) fixed by the seam labels."""
    f = np.empty((len(h) + 1, *h.shape[1:]))
    f[0] = diagonal
    v = -h[0] / 18
    q = f[0] + v
    f[1] = 2 * q - f[0]
    for n in range(1, len(h)):
        v -= h[n] / 9
        q += v
        f[n + 1] = 2 * q - f[n]
    if np.max(abs(f)) > 2 / np.sqrt(3) + 1e-7:
        raise ArithmeticError("Phase branch")
    return f.round(14).tolist()


def observations(h, names):
    # For two outward differences of one triangle the third has opposite sum.
    signed = {}
    for i, name in enumerate(names):
        x = h[:, 2 * i : 2 * i + 2, 2 * i : 2 * i + 2]
        self_three = np.stack((x[:, 0, 0], x[:, 1, 1], x.sum(axis=(1, 2))), axis=1)
        signed[name] = phases(self_three, 1)
    for (i, a), (j, b) in combinations(enumerate(names), 2):
        x = h[:, 2 * i : 2 * i + 2, 2 * j : 2 * j + 2]
        signed[a + b] = phases(x.reshape(len(x), 4), 0)
    return signed


def prepare():
    level = 8
    p, r, on, meta, journal = load(level)
    chart = geometry(p, r, on)
    if not np.array_equal(chart.hops, journal):
        raise ValueError("Receipt mismatch")
    stations = locate(chart, p, level, POINTS)
    ap = apertures(chart, stations)
    h = np.array(list(recurrence(chart, ap, np.eye(ap.shape[0]), HORIZON)))
    if np.max(abs(h - h.swapaxes(1, 2))) > 1e-11:
        raise ArithmeticError("Reciprocity")
    return {
        "scope": "Computed phase increments for matched writes on free-field copies of the Level 8 chart. Singles give three outward self increments, pairs give the four mixed increments on slots 0,1 in row order. All are normalized f, prior to counting noise.",
        "chart": chart.summary | meta,
        "stations": stations,
        "increments": observations(h, list(stations)),
    }


if __name__ == "__main__":
    print(json.dumps(prepare(), separators=(",", ":")))
