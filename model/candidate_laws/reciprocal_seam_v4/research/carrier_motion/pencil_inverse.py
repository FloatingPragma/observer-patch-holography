"""Exact observability of curvature at the twelve calibrated directions.

A nonzero determinant modulo 19 certifies a nonzero real determinant.
This computation designs a measurement. No optical tides were sampled.
"""

import json
from itertools import combinations, combinations_with_replacement, product
from math import sqrt

import numpy as np

from .registration import HERE, digest

P = 19
PAIRS = list(combinations(range(4), 2))
ENTRIES = list(combinations_with_replacement(range(6), 2))
IJ = np.array(ENTRIES).T
FIVE = list(combinations(range(12), 5))
NINE = [z for z in combinations(range(12), 9) if len({x // 2 for x in z}) == 6]


def rays(phi):
    return np.array(
        [
            np.roll([0, s, t * s * phi], r)
            for r, t, s in product(range(3), (1, -1), (1, -1))
        ]
    )


def wedge(a, b):
    return np.array([a[i] * b[j] - a[j] * b[i] for i, j in PAIRS])


def form(x, y):
    i, j = IJ
    return x[i] * y[j] + (i != j) * x[j] * y[i]


def design(phi, length):
    # L²=2+phi. On each ray the two peripheral vectors have lengths 1,L.
    # Multiply both by L after normalization to avoid dividing in the field.
    area = []
    shape = []
    e = np.eye(6, dtype=int)
    bianchi = form(e[0], e[5]) - form(e[1], e[4]) + form(e[2], e[3])
    tide = form(e[0], e[0])
    for n in rays(phi):
        k = np.r_[length, n]
        v = (n == 0).astype(int)
        x = wedge(k, np.r_[0, length * v])
        y = wedge(k, np.r_[0, np.cross(n, v)])
        area.append(form(x, x) + form(y, y))
        shape.append([form(x, x) - form(y, y), 2 * form(x, y)])
    return np.stack([bianchi, tide]), np.array(area), np.array(shape)


def certificate(matrices):
    # Row operations in the prime field. Keep one pivot product per matrix.
    a = matrices % P
    m, n, n2 = a.shape
    assert n == n2
    row = np.arange(m)
    det = np.ones(m, dtype=int)
    for j in range(n):
        k = j + np.argmax(a[:, j:, j] != 0, axis=1)
        a[:, j], a[row, k] = a[row, k].copy(), a[:, j].copy()
        piv = a[:, j, j].copy()
        assert min(piv) > 0
        det = (det * piv * np.where(k == j, 1, -1)) % P
        inv = np.array([pow(int(x), -1, P) for x in piv])
        a[:, j + 1 :, j:] = (
            a[:, j + 1 :, j:]
            - a[:, j + 1 :, j, None] * inv[:, None, None] * a[:, None, j, j:]
        ) % P
    assert min(det) > 0
    return np.bincount(det, minlength=P).tolist()


def prove():
    # phi=5 and L=8 solve phi²=phi+1, L²=2+phi in the residue field.
    assert (5**2 - 5 - 1) % P == (8**2 - 2 - 5) % P == 0
    fixed, area, shape = design(5, 8)
    assert len(NINE) == 160 and len(FIVE) == 792

    def matrix(a, b):
        return np.vstack([fixed, area[list(a)], shape[list(b)].reshape(10, 21)])

    return {
        "prime": P,
        "phi": 5,
        "length": 8,
        "base_nine": NINE[0],
        "base_five": FIVE[0],
        "nine_determinant_counts": certificate(
            np.array([matrix(a, FIVE[0]) for a in NINE])
        ),
        "five_determinant_counts": certificate(
            np.array([matrix(NINE[0], b) for b in FIVE])
        ),
    }


def optics():
    # A prediction using the source of the existing beam calculation.
    # Comparing raw log areas at two lengths removes a constant log bias.
    directory = HERE.parents[1] / "openwave"
    path = directory / "row_27/beam_optics.json"
    src = directory / "row_26/null_beam.json"
    b = json.loads(path.read_bytes())
    s = json.loads(src.read_bytes())
    assert (
        s["manifest_sha256"]
        == b["manifest_sha256"]
        == digest(directory / "slice202/receipts/level202-r13952/manifest.json")
    )
    assert s["group"] == b["group"] == 4077605815 and b["calibration"] == src.name
    assert abs(b["A_star"] ** 4 * b["strength"][-1] - b["central_source"]) < 1e-14
    p, q = b["pencils"][:2]
    assert [p["affine_length"], q["affine_length"]] == [1 / 16, 1 / 8]
    opposite = q["counter"] - p["counter"]
    base = -4 * b["central_source"] * (q["weight"] - p["weight"])
    assert abs(opposite - base) < 1e-14
    return {
        "scope": "Conditional change of log area per coupling at 1/8 minus 1/16. No measured propagation.",
        "group": b["group"],
        "manifest_sha256": b["manifest_sha256"],
        "parent_sha256": digest(path),
        "source_sha256": digest(src),
        "cosines": [1, 1 / sqrt(5), -1 / sqrt(5), -1],
        "multiplicities": [1, 5, 5, 1],
        "predicted": [
            opposite * (1 - z) ** 2 / 4 for z in (1, 1 / sqrt(5), -1 / sqrt(5), -1)
        ],
    }


def make():
    return {"certificate": prove(), "beam": optics()}


if __name__ == "__main__":
    print(json.dumps(make(), indent=2))
