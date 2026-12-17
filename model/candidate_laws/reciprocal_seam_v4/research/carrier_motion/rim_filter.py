"""Calibrate a positive temporal average at either of two electric receivers.

The complete input to the inverse consists of unaligned electric triples,
the local write intervals and a precision bound. No orientation recovery,
panel matching, circuit chart, spectral data or supplied positions.
"""

import json
from fractions import Fraction as F

import numpy as np

from . import lap_map, registration

Q = 10**12


def matrix(panel):
    # The cold launch has y(-1) = y(0). Its half-slot average measures
    # the cosine propagator. Leave out an arbitrary launch column.
    z = np.asarray(panel["triples"], dtype=np.int64)
    m = (z[:, :-1, :-1] + z[:, 1:, :-1]).reshape(-1, z.shape[-1] - 1)
    return m


def estimate(m, scale):
    b = np.column_stack((m, np.full(len(m), 2 * scale, dtype=np.int64)))
    return np.rint(np.linalg.pinv(b / (2 * scale), rcond=1e-10) * Q).astype(np.int64)


def certify(m, scale, r, eps=lap_map.EPS):
    # Exact row norm test even for an imperfectly conditioned proposal.
    n = m.shape[1] + 1
    b = np.column_stack((m, np.full(len(m), 2 * scale, dtype=np.int64)))
    if r.shape != (n, len(m)):
        raise ValueError("Incomplete inverse")
    err = r.astype(object) @ b.astype(object)
    err[np.diag_indices(n)] -= Q * 2 * scale
    norm = F(int(max(abs(r.astype(object)).sum(axis=1))), Q)
    budget = (n - 1) * eps
    defect = F(int(max(abs(err).sum(axis=1))), 2 * scale * Q) + norm * budget
    if defect >= 1:
        raise ValueError("A missing circuit direction")
    w = r[-1]
    total = int(w.sum())
    if min(w) <= 0 or total <= 0:
        raise ValueError("No positive protocol")
    residual = F(int(sum(abs(err[-1, :-1]))), 2 * scale * total) + budget
    distance = residual * norm / (1 - defect)
    if F(int(w.min()), total) <= distance:
        raise ValueError("Unresolved positivity")
    return {
        "inverse_norm": float(norm),
        "inverse_defect_upper": float(defect),
        "residual_upper": float(residual),
        "exact_weight_l1_radius": float(distance),
        "least_weight": int(w.min()) / total,
        "largest_weight": int(w.max()) / total,
    }


def solve(panel, centres, scale):
    m = matrix(panel)
    r = estimate(m, scale)
    report = certify(m, scale, r)
    offsets = (np.array(centres)[:, None] + np.arange(2)).ravel()
    if len(offsets) != len(m) or min(offsets) < 1:
        raise ValueError("Bad clock registration")
    # At deployment sample T+t or T-t with equal probability.
    return {
        "link": panel["link"],
        "centre_write": int(max(offsets)),
        "offsets": offsets.tolist(),
        "integer_weights": r[-1].tolist(),
        "certificate": report,
    }


def make():
    data = lap_map.samples()
    return {
        "scope": "2a. Positive weights from one scalar electric receiver per panel. Fresh stopped comparisons on the free field, with symmetric delays on that receiver's own writes. No field or spatial map is given to the inverse.",
        "release": data["release"],
        "seed": data["seed"],
        "records_sha256": registration.digest(lap_map.DATA),
        "levels": [
            {
                "level": t["level"],
                "manifest_sha256": t["manifest_sha256"],
                "archive_sha256": t["archive_sha256"],
                "receivers": [
                    solve(p, t["centres"], data["scale"]) for p in t["panels"]
                ],
            }
            for t in data["surveys"]
        ],
    }


if __name__ == "__main__":
    print(json.dumps(make(), indent=1, allow_nan=False))
