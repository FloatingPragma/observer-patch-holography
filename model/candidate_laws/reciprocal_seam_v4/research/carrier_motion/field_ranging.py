"""Compare the two surface Wick filters on apertures set by the mark records.

The coupling here is a detector choice. All wave numbers supplied by the
surface comparison are planar. Only the reader in 'recover' locates points.
"""

import json

import numpy as np

from ..conformal_path import normal_translation as fields
from . import mark_depth as marks
from .registration import HERE, digest

INPUT = HERE / "mark_depth.json"
# The detector has common resolution 26 b. No common phase clock between
# the surface and the moving mark is needed for the equal-lag comparisons.
RESOLUTION = 26.0
LAUNCHES = (209, 1631, 5229)


def masks(record, bank):
    freq = np.array(record["records"][bank]["training"])
    starts = [record["order"].index(n) * 3 for n in LAUNCHES]
    subset = np.r_[
        marks.stops(np.array(record["order"])), np.add.outer(starts, [0, 2]).ravel()
    ]
    # Each team's independent planar baselines, normalized in b.
    basis = np.diag([8 * np.sqrt(3), 12.0])
    u = marks.locate(freq[subset], np.vstack([np.zeros(2), basis]))
    return u / RESOLUTION


def measure(settings, bank, power):
    w2, w4 = [fields.waves(k, power, fields.SEEDS[bank] + k) for k in (2, 4)]
    n = len(settings)
    data = np.zeros((2, n, n))
    for i, (x, y, z) in enumerate(settings):
        for j, (r, s, h) in enumerate(settings[: i + 1]):
            even, odd = fields.compare((x - r, y - s, 0, z, h), w2, w4)
            data[:, i, j] = data[:, j, i] = [even.real, odd.real]
    return data


def recover(observed):
    # Equal lag. With a common spectral resolution, self-normalization
    # removes an unknown constant positive gain on each setting.
    root = np.sqrt(np.diag(observed))
    sq = np.outer(root, root) / observed - 1
    # Only the readings to the first four settings enter this inverse.
    g = (sq[:1, 1:4] + sq[1:4, :1] - sq[1:4, 1:4]) / 2
    least = float(np.linalg.eigvalsh(g).min())
    frame = np.linalg.cholesky(g)
    dot = (sq[:, :1] + sq[:1, 1:4] - sq[:, 1:4]) / 2
    position = np.linalg.solve(frame, dot.T).T
    return position, sq, least


def align(source, target):
    u, _, vt = np.linalg.svd(source[1:4].T @ target[1:4])
    return u @ vt


def run(power=16):
    record = json.loads(INPUT.read_text())
    settings = [masks(record, b) for b in range(2)]
    readings = [measure(s, b, power) for b, s in enumerate(settings)]
    fit = [recover(r.sum(axis=0)) for r in readings]
    a, b = [item[0] for item in fit]
    rotation = align(a, b)
    residual = a @ rotation - b
    dt = 2 * record["clock"]["active_interval"]
    hold = np.triu_indices(6, 1)
    sq = marks.square(a[4:])[hold]
    check = fit[1][1][4:, 4:][hold]
    truth = marks.square(settings[1][4:])[hold]
    errors = []
    for image, s in zip(readings, settings, strict=True):
        control = image[0]
        ref = np.sqrt(control.diagonal())
        lost = control / np.outer(ref, ref)
        target = 1 / (1 + marks.square(s))
        errors.append(
            [
                float(abs(image.sum(axis=0) - target).max()),
                float(abs(lost - target).max()),
            ]
        )
    return {
        "input_sha256": digest(INPUT),
        "manifest_sha256": record["manifest_sha256"],
        "settings": {
            "anchors": list(marks.SHARED),
            "launches": list(LAUNCHES),
            "resolution_b": RESOLUTION,
        },
        "quadrature": 2**power,
        "least_gram_eigenvalues": [j[-1] for j in fit],
        "held_out_pairs": len(sq),
        "max_predicted_square_error": float(max(abs(sq - check))),
        "max_error_against_mark_squares": float(max(abs(sq - truth))),
        "max_position_error_b": float(
            RESOLUTION * np.max(np.linalg.norm(residual[4:], axis=1))
        ),
        "max_velocity_error_b": float(
            RESOLUTION
            * np.max(np.linalg.norm(residual[5::2] - residual[4::2], axis=1))
            / dt
        ),
        "full_and_even_only_errors": errors,
        "covariance": [r.sum(axis=0).round(10).tolist() for r in readings],
    }


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
