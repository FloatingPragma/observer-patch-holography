"""Fit two five-point surveys separately and forecast all 55 copy comparisons.

The input is station signs on independent trials. The launch settings,
centre, expected radii and shape do not enter the reconstruction.
"""

import json
from itertools import combinations_with_replacement

import numpy as np

from . import focus_source as src
from . import joined_motion as joint
from . import joined_range as r
from .focus_reading import clock
from .registration import HERE, digest

DATA = HERE / "rim_signs.json"
PLAN = HERE / "rim_forecast.json"
PAIRS = list(combinations_with_replacement(range(10), 2))


def fit(d, anchors, records, n, dt):
    hits = [row for case in records for row in case]
    assert len(hits) == 10 and all(set(row) == set("*" + anchors) for row in hits)
    y = np.array([[(2 * row[i] - n) / n for i in "*" + anchors] for row in hits])
    g = y[:, 0]
    assert g.min() > 0.022 and g.max() < 0.075
    m = np.zeros((10, 9))
    m[:, joint.index(anchors)] = 8 * (1 - y[:, 1:] / g[:, None])
    assert abs(m - 8).max() < 8.1
    p = joint.points(d, anchors, m)
    squared = ((p[:, None] - p) ** 2).sum(axis=2)
    # The centre is the unique label equidistant from its four peers.
    centres = []
    for k in (0, 1):
        block = squared[k::2, k::2]
        spread = np.ptp(block[~np.eye(5, dtype=bool)].reshape(5, 4), axis=1)
        centres.append(int(np.argmin(spread)))
    assert centres[0] == centres[1]
    c = centres[0]
    delta = np.delete(p.reshape(5, 2, 3) - p[2 * c : 2 * c + 2], c, axis=0)
    return {
        "idle": g.tolist(),
        "points": p.tolist(),
        "centre": c,
        "interval": dt,
        "velocities": ((p[1::2] - p[::2]) / dt).tolist(),
        "radii": np.linalg.norm(delta, axis=2).tolist(),
        "point_squares": [squared[i, j] for i, j in PAIRS],
    }


def make():
    raw = json.loads(DATA.read_bytes())
    cal = json.loads(src.PILOT.read_bytes())
    for k in ("manifest_sha256", "registration_sha256", "holders"):
        assert raw[k] == cal[k]
    assert raw["cuts"] == [1, 6] and raw["attempts"] == 2**60
    d = src.matrix()
    _, dt = clock()
    records = {
        l: fit(d, anchors, raw["receivers"][l], raw["attempts"], interval)
        for (l, anchors), interval in zip(src.ANCHORS.items(), dt, strict=True)
    }
    return {
        "manifest_sha256": raw["manifest_sha256"],
        "ruler_sha256": digest(r.PLAN),
        "signs_sha256": digest(DATA),
        "surveys": records,
    }


if __name__ == "__main__":
    print(json.dumps(make(), indent=1))
