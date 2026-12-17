"""An independent bound on the displacement determinant from E alone.

The positions are reconstructed from six linear contrasts of arrival
counts. The choice of rows uses only the registered contact response.
Keep these estimates separate from the original E forecast.
"""

from fractions import Fraction as F
from itertools import combinations
from math import exp

import numpy as np

from .contrast_bounds import ONE, ball, det_box

WRITES = (4, 5, 13, 14, 18, 22)
TOL = F(7, 10000)


def inverse(matrix):
    n = len(matrix)
    a = [
        [F(x) for x in row] + [F(int(i == j)) for j in range(n)]
        for i, row in enumerate(matrix)
    ]
    for k in range(n):
        i = next(i for i in range(k, n) if a[i][k])
        a[k], a[i] = a[i], a[k]
        a[k] = [z / a[k][k] for z in a[k]]
        for j in range(n):
            if k == j:
                continue
            a[j] = [y - a[j][k] * x for x, y in zip(a[k], a[j], strict=True)]
    return np.array([row[n:] for row in a], dtype=object)


def selectors(ap):
    rows = []
    offset = []
    for a, b, r, s in ap[[0, 4]].transpose(0, 2, 1):
        rows.extend(
            [
                [a[0], 0, 0, a[1], 0, 0],
                [-b[0], 0, 0, -b[1], 0, 0],
                [0, r[0], -s[0], 0, r[1], -s[1]],
                [0, s[0], r[0], 0, s[1], r[1]],
            ]
        )
        offset.extend([0, b.sum(), 0, 0])
    return np.array(rows), np.array(offset)


def best_rows(design, ap):
    # The finite search concerns only the calibration, never an outcome.
    rays = selectors(ap)[0]
    distinct = np.sort(np.unique(design, axis=0, return_index=True)[1])
    ids = np.array(list(combinations(distinct, 6)))
    live = ids[abs(np.linalg.det(design[ids])) > 1e-10]
    effect = abs(rays @ np.linalg.inv(design[live])).sum(axis=2).max(axis=1)
    j = np.argmin(effect)
    return live[j] + 3, float(effect[j])


def bound(raw, base, design, ap):
    rows = np.array(WRITES) - 3
    sel, offset = selectors(ap)
    coeff = np.vectorize(F, otypes=[object])(sel) @ inverse(design[rows])
    assert np.array_equal(coeff @ np.vectorize(F, otypes=[object])(design[rows]), sel)
    norm = abs(coeff).sum(axis=1)
    assert max(norm) < F(5814, 1000)
    count = raw["presence_copies"]
    points = []
    for record in raw["records"]:
        data = [F(record["E"][j], count) - F(base[j]) for j in rows]
        values = coeff @ data + np.array([F(a) for a in offset])
        intervals = [ball(a, TOL * b) for a, b in zip(values, norm, strict=True)]

        def position(a, b, x, y):
            z = ((ONE + ONE) * a * b - x.square() - y.square()).root()
            return (x / b, y / b, z / b)

        points.append((position(*intervals[:4]), position(*intervals[4:])))
    initial = det_box([points[i][0] for i in [0, 4, 5, 6]])
    final = det_box([p[1] for p in points[:4]])
    moves = [[x - y for x, y in zip(p[1], p[0], strict=True)] for p in points[:4]]
    changes = det_box(moves)
    return {
        "writes": list(WRITES),
        "tolerance": float(TOL),
        "max_absolute_row_sum": round(float(max(norm)), 9),
        "position_determinant": initial.report(),
        "finish_determinant": final.report(),
        "displacement_determinant": changes.report(),
        "risk_all_E_G": 4
        * 22
        * len(points)
        * exp(-2 * count * (float(TOL) - 1e-9) ** 2),
    }
