"""Read both centres without the aperture matrix, terminal or angular data.

Only four matching preparation names determine a Lorentz change of frame.
A zero bearing stands for an unresolved direction at the origin.
"""

import json

import numpy as np

from . import signal_reader as sr
from .registration import digest
from .signal_comparison import error, tidy

ETA = np.diag([1.0, -1.0, -1.0, -1.0])


def fit(records, namelist, refs):
    xyz = sr.sight(records, namelist, refs)
    radius, bearing, velocity = sr.views(xyz)
    v2 = -np.einsum("ij,jk,ik->i", velocity, ETA, velocity)
    dot = np.einsum("ij,jk,ik->i", xyz[::2], ETA, velocity)
    c = xyz @ ETA @ xyz.T
    mask = np.array([n not in refs for n in namelist])
    span = xyz[[0, 8, 10, 12]]
    result = {
        "uses": refs,
        "radius": tidy(radius),
        "bearing": tidy(bearing),
        "tangent_per_write": tidy(velocity),
        "speed_per_write": tidy(np.sqrt(np.maximum(v2, 0))),
        "cross_check": {
            "cosh_outside_references": error((c - records)[np.ix_(mask, mask)]),
            "unit_defect": error(np.diag(c) - 1),
            "orthogonality_at_start": error(dot),
            "four_initial_determinant": float(np.linalg.det(span @ ETA @ span.T)),
            "step_gram": tidy(-velocity[:4] @ ETA @ velocity[:4].T),
            "start_spread": error(xyz[:8:2] - xyz[0]),
        },
    }
    return xyz, velocity, result


def align(first, second, indices):
    x, v = first
    y, w = second
    matrix = np.linalg.solve(x[indices], y[indices])
    # One map for points and for all tangents. Recompute the bearing
    # only after changing centre. Comparing native angles is not invariant.
    r, b, _ = sr.views(y)
    u, n, _ = sr.views(x @ matrix)
    live = (r > 1e-6) & (u > 1e-6)
    return matrix, {
        "map": tidy(matrix),
        "time_orientation": float(matrix[0, 0]),
        "preserves_pairing": error(matrix @ ETA @ matrix.T - ETA),
        "max_position_error": error(x @ matrix - y),
        "max_radius_error": error(r - u),
        "max_bearing_error": error(n[live] - b[live]),
        "max_velocity_error": error(v @ matrix - w),
        "without_map": error(v - w),
    }


def run():
    meta, cal, (raw,) = sr.load()
    start = meta["panels"][0].index("0.3")
    names = meta["panels"][0][start:]
    frames = []
    output = []
    for bank in (0, 1):
        for end in (0, 1):
            freq = sr.local(raw[bank, start:, start:], end)
            local = sr.local(cal, end)
            # One signed sum only, even when the receivers do not know
            # the probability of one or of two marks having been launched.
            coeff = np.linalg.inv(local[1:, sr.SLOTS])[:, -1]
            c = sr.cosh(freq[..., sr.SLOTS] @ coeff)
            x, v, fit_report = fit(c, names, sr.FRAMES[end])
            frames.append((x, v))
            output.append({"aperture": bank, "end": end, **fit_report})
    ids = [names.index(s) for s in sr.FRAMES[0]]
    joins = {}
    for i, j in ((0, 1), (1, 3), (0, 3), (0, 2), (2, 3)):
        joins[i, j] = align(frames[i], frames[j], ids)
    m = joins[0, 1][0] @ joins[1, 3][0]
    n = joins[0, 2][0] @ joins[2, 3][0]
    return {
        "manifest_sha256": meta["manifest_sha256"],
        "source_sha256": digest(sr.SOURCE),
        "names": names,
        "four_matches": sr.FRAMES[0],
        "charts": output,
        "changes": {f"{i} to {j}": item for (i, j), (_, item) in joins.items()},
        "two_paths_to_last": error(m - n),
        "direct_vs_composed": error(m - joins[0, 3][0]),
    }


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
