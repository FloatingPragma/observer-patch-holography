"""Can two observers in one patch identify the same linear fluctuation?"""

import json
from math import sqrt

import numpy as np
from scipy import sparse

from .merged_chart import block, board
from .merged_source import instruments


def target(offset):
    d = np.asarray(offset)
    return (np.eye(2) - np.outer(d, d) / 2) * np.exp(-d @ d / 4)


def station(chart, xy, labels, level):
    # Centres in the first base triangle. Labels from block are sorted.
    owners = chart.points[: 4**level]
    ids = np.searchsorted(labels, owners)
    centres = xy[ids].mean(axis=1)
    r = np.linalg.norm(centres, axis=1)
    r[~chart.member[: len(r)]] = np.inf
    return int(np.argmin(r))


def compare_centres(chart, region, radius, d):
    labels, x, a = region
    displaced = x - radius * d
    if (5 + np.linalg.norm(d)) * radius >= 2**8 * sqrt(3) / 6:
        raise ValueError("Insufficient margin")
    b = station(chart, displaced, labels, 8)
    if b == a:
        raise ValueError("No distinct station")
    origin = instruments(chart, [region], radius)
    other = instruments(chart, [(labels, displaced, b)], radius)
    # At zero count the phase-response bilinear form is the Gram matrix.
    restored = instruments(chart, [(labels, displaced + radius * d, b)], radius)
    cross = (origin @ other.T).toarray()
    error = sparse.linalg.norm(origin - restored)
    return {
        "radius": radius,
        "stations": [a, b],
        "offset": d.tolist(),
        "prediction": target(d).round(12).tolist(),
        "cross": cross.round(12).tolist(),
        "max_error": float(abs(cross - target(d)).max()),
        "operator_norm": float(np.linalg.norm(cross, 2)),
        "aligned_error": float(error),
    }


def run():
    chart = board(8)
    region = block(chart, 8, 0)
    return {
        "scope": "Zero-lag transverse response on one patch. The comparison supplies the common local axes, centre shift and apertures. The second reader must have reports over both supports.",
        "chart": chart.summary,
        "tests": [
            compare_centres(chart, region, r, np.array(d))
            for r in (4, 8, 11)
            for d in ((sqrt(2), 0), (1.0, 1.0))
        ],
    }


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
