"""A signed timing comparison and a lower bound on independent detector inputs."""

from collections import Counter
from itertools import product
import json
from math import sqrt
from pathlib import Path

import numpy as np

from . import eleven_faces as faces

OUT = Path(__file__).with_suffix(".json")
ROUTES = ("JF", "LK", "JK", "LF")
SIGNS = np.array([1, 1, -1, -1])
CASES = ((5, 8, 7, 10), (5, 8, 3, 10), (11, 13, 12, 10), (5, 8, 3, 9))


def times(signals):
    hits = np.abs(signals) > 0.0012
    if not np.all(hits.any(axis=0)):
        raise ValueError("a first arrival is unresolved")
    return hits.argmax(axis=0) + 1


def routes(block, menu):
    return np.column_stack([block[:, menu[i], menu[j]] for i, j in ROUTES])


def material():
    s = np.array([1, 4, 2, 5])
    c = 1 / sqrt(5)
    phi = (1 + sqrt(5)) / 2
    e = s % 2
    h = e + (2 * e - 1) * phi
    xyz = np.stack(
        (s * sqrt((1 + c) / 2), h * sqrt((1 - c) / 2), np.full(4, sqrt((1 - c) / 2))),
        axis=1,
    )
    r = dict(zip("JLKF", xyz, strict=True))
    return [float(np.linalg.norm(r[i] - r[j])) for i, j in ROUTES]


def kernel(block):
    return block[..., [5, 13, 6], :][..., [7, 3, 12]]


def report():
    record = json.loads(faces.OUT.read_text())
    p = np.array(record["first_four"])
    menu = record["faces"]
    count = Counter()
    picked = []
    floor = 1.0
    for key in product(*(menu[h] for h in "JLKF")):
        if len(set(key)) < 4:
            continue
        values = routes(p, dict(zip("JLKF", key, strict=True)))
        t = times(values)
        floor = min(floor, float(min(values[t - 1, np.arange(4)])))
        d = int(SIGNS @ t)
        count[d] += 1
        if key in CASES:
            picked.append(
                dict(apertures=key, times=t.tolist(), contrast=d, bins=[d - 2, d + 2])
            )
    w = np.eye(15)[np.array([menu[h] for h in "JLKF"])].sum(axis=1)
    w /= np.sqrt(record["areas"])
    w /= w.sum(axis=1)[:, None]
    pooled = times(routes(w @ p @ w.T, dict(zip("JLKF", range(4), strict=True))))
    each = kernel(p)
    checks = []
    for z in (0.5, 0.75):
        weighted = kernel(faces.transform(z))
        checks.append(
            dict(
                z=z, singular_values=np.linalg.svd(weighted, compute_uv=False).tolist()
            )
        )
    return dict(
        homes={k: record["homes"][k] for k in "JLKF"},
        routes=ROUTES,
        lengths=material(),
        length_contrast=float(SIGNS @ material()),
        pooled=pooled.tolist(),
        all_distinct=dict(sorted(count.items())),
        examples=picked,
        minimum=floor,
        first=each[0].tolist(),
        second=each[1].tolist(),
        singular_values=np.linalg.svd(each[1], compute_uv=False).tolist(),
        determinant=float(np.linalg.det(each[1])),
        filtered=checks,
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2, allow_nan=False) + "\n")
