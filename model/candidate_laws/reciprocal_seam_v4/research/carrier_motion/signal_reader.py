"""Local arrival clocks. A reader gets one marginal, including all misses.

The reply path has no observer with access to both clocks before comparison.
Each receiver calibrates on four preparations and a blank. Neither colour
analysis nor telling the receiver which launch succeeded is required.
"""

import json

import numpy as np

from .registration import HERE, digest

SOURCE = HERE / "first_signal.json"
LATER = HERE / "signal_later.json"
# Withhold the fourth and sixth detections, and every joint probability.
SLOTS = (0, 1, 2, 4)
# Use interior sightings only. Each team chooses its origin and three axes.
FRAMES = (("0.3", "4.3", "5.3", "6.3"), ("1.7", "0.7", "2.7", "3.7"))


def load(source=SOURCE):
    meta = json.loads(source.read_bytes())
    path = source.with_suffix(".npz")
    assert meta["records_sha256"] == digest(path)
    assert meta["registration_sha256"] == digest(HERE / "collision_paths.json")
    assert meta["preparation_sha256"] == digest(HERE / "kinematic_source.json")
    with np.load(path, allow_pickle=False) as z:
        cal = z["calibration"] / meta["calibration_grid"]
        panels = [z[str(k)] / meta["grid"] for k in range(len(meta["panels"]))]
    for row in [cal, *panels]:
        assert row.min() >= 0 and abs(row.sum(axis=(-2, -1)) - 1).max() < 3e-13
    return meta, cal, panels


def local(table, end):
    return table.sum(axis=-1 if end == 0 else -2)


def recover(cal, freq):
    """The last two mixture weights describe two arrivals.

    Each pair of releases uses independent selection. The two middle
    clock records need no observation or matching by the other end.
    """
    mat = cal[1:, SLOTS]
    entries = freq[..., SLOTS]
    w = entries @ np.linalg.inv(mat)
    a, b, same, other = np.moveaxis(w, -1, 0)
    pair = same + other
    assert pair.min() > 0
    return {
        "weights": np.concatenate([1 - w.sum(axis=-1, keepdims=True), w], axis=-1),
        "left": a + pair,
        "right": b + pair,
        "overlap": 1 - 2 * other / pair,
        "other": other,
    }


def geometry(overlap, names, references):
    """One observer's frame from distances to four named sightings."""
    indices = [names.index(key) for key in references]
    axes = indices[1:]
    # Only self readings and the four columns are used to locate the marks.
    norms = np.diag(overlap)
    cols = norms[:, None] + norms[indices] - 2 * overlap[:, indices]
    dot = (cols[:, :1] + cols[axes, 0] - cols[:, 1:]) / 2
    gram = dot[axes]
    basis = np.linalg.cholesky((gram + gram.T) / 2)
    return np.linalg.solve(basis, dot.T).T, gram


def motion(points):
    return (points[1::2] - points[::2]) / 4


def transform(a, b, indices):
    """Map points by right multiplication. No measurements outside the four."""
    i, *rest = indices
    r = np.linalg.solve(a[rest] - a[i], b[rest] - b[i])
    return r, b[i] - a[i] @ r


def cosh(other):
    assert other.min() > 0
    q = np.sqrt(np.diag(other))
    return other / np.outer(q, q)


def weights(source, partner):
    """Homogeneous predictions to the complete table of five probabilities."""
    x, y = source[..., 0], partner[..., 0]
    both = np.outer(x, y)
    other = (both - source[:, 1:] @ partner[:, 1:].T) / 2
    return np.stack(
        [
            np.outer(1 - x, 1 - y),
            np.outer(x, 1 - y),
            np.outer(1 - x, y),
            both - other,
            other,
        ],
        axis=-1,
    )


def joint(w, cal):
    return np.einsum("...k,kab->...ab", w, cal)


def sight(c, names, anchors):
    """Interior reconstruction from scale-free clock ratios only.

    In the receiver's rest space at its reference mark o the three
    displacement probes have Gram entries C_io C_jo - C_ij. Distances
    to those three and o suffice to recover every sighting.
    """
    o, *axes = [names.index(t) for t in anchors]
    depth = c[:, o]
    columns = np.outer(depth, depth[axes]) - c[:, axes]
    frame = np.linalg.cholesky((columns[axes] + columns[axes].T) / 2)
    spatial = np.linalg.solve(frame, columns.T).T
    return np.column_stack([depth, spatial])


def logarithm(a, b):
    """Tangent at a pointing to b, of length d(a,b). Handles coincidence."""
    c = np.maximum(1, a[:, 0] * b[:, 0] - np.sum(a[:, 1:] * b[:, 1:], axis=1))
    d = np.arccosh(c)
    ratio = np.divide(d, np.sinh(d), out=np.ones_like(c), where=d != 0)
    return (b - c[:, None] * a) * ratio[:, None]


def views(points):
    """Distance, unit bearing and mean geodesic velocity per preparation."""
    azimuth = points[:, 1:]
    size = np.linalg.norm(azimuth, axis=1)
    bearing = np.divide(
        azimuth, size[:, None], out=np.zeros_like(azimuth), where=size[:, None] > 1e-7
    )
    return np.arcsinh(size), bearing, logarithm(points[::2], points[1::2]) / 4
