"""Two tagged colour triples on one survey, with and without a screening gap."""

from itertools import combinations, product
from pathlib import Path
import json
import numpy as np
from scipy.sparse import csr_matrix

from . import shape_floor as s

OUT = Path(__file__).with_suffix(".json")
G = 108 * s.G
F = s.UNIT
C = 7
TARGET = {"N": 391000, "P": 614000}


def certify(diag, edges, target, steps=350):
    # Compare componentwise against the requested price. Cap only the search.
    i, j = zip(*edges, strict=True) if edges else ([], [])
    a = csr_matrix((np.ones(len(i), dtype=np.int64), (i, j)), shape=(len(diag),) * 2)
    d = np.array(diag, dtype=np.int64) - 108 * target
    assert 0 < min(d) and max(d) < 3 * 10**9
    assert (a @ np.ones(len(d), int)).max() <= 12
    assert (a - a.T).nnz == 0
    u = np.full(len(d), 10**7, np.int64)
    for _ in range(steps):
        y = G * (a @ u)
        if np.all(d * u >= y):
            return u, a
        u = np.minimum(10**9, (y + d * u + 2 * d - 1) // (2 * d))
    raise ArithmeticError((min(d * u - y), max(u)))


def anchor():
    positions = list(combinations(range(1, 35), 3))
    ids = {x: i for i, x in enumerate(positions)}
    field = np.array(positions) @ [5, 3, 1]
    out = np.array([int(x[-1] == 34) for x in positions])
    edges = []
    for i, x in enumerate(positions):
        for j in range(3):
            for step in [-1, 1]:
                y = (*x[:j], x[j] + step, *x[j + 1 :])
                if y in ids:
                    edges.append((i, ids[y]))
    u, a = certify(field * F + (6 - out) * G, edges, 405522, 1200)

    def dot(z):
        return sum(int(i) * int(j) for i, j in zip(u, z, strict=True))

    b = dot(field * u)
    k = dot(6 * u - a @ u)
    power = dot(u)
    assert F * b + (G + 108) * k < 108 * 405527 * power
    return dict(field=b, exchange=k, norm=power, size=len(u))


def block(side, mask, ltail, rtail):
    r = 4 if side == "N" else 3
    n = r + 4
    layouts = []
    left = (1,) if side == "P" else ((C + 1,) if ltail else range(1, C + 1))
    right = (C + 1,) if rtail else range(1, C + 1)
    for low in combinations(range(n), n - 6):
        for a, b in product(left, right):
            sep = (*mask, b) if side == "P" else (a, *mask, b)
            if sep[r - 1] > 1 and sum(i < r for i in low) == r - 3:
                continue
            layouts.append((low, a, b))
    ids = {k: i for i, k in enumerate(layouts)}
    edges = []
    diag = []
    for i, (low, a, b) in enumerate(layouts):
        sep = (*mask, b) if side == "P" else (a, *mask, b)
        field = 0 if side == "N" else -3
        h = 0 if side == "N" else 179000 * 108
        screened = sum(k < r for k in low) == r - 3
        rank = 0
        for j, d in enumerate(sep):
            field += -3 if j in low else 1
            rank += int(j not in low)
            h += F * d * field**2
            if d == 1:
                if (j in low) != (j + 1 in low):
                    h += G
                    other = tuple(sorted(set(low) ^ {j, j + 1}))
                    edges.append((i, ids[other, a, b]))
                elif j not in low:
                    h += 2 * G // 3 if rank == 3 else 2 * G
            elif screened and j in (r - 2, r):
                h += G
        for x, y in ((a - 1, b), (a + 1, b), (a, b - 1), (a, b + 1)):
            if (low, x, y) in ids:
                h += G
                edges.append((i, ids[low, x, y]))
        diag.append(h)
    return diag, edges


def blocks(side):
    for mask in product((1, 2), repeat=5):
        for lt, rt in product(
            ([False] if side == "P" else [False, True]), [False, True]
        ):
            yield mask, lt, rt, block(side, mask, lt, rt)


def report():
    from . import neutral_reach as n

    holders, _ = n.chart()
    data = {"manifest": s.report()["manifest"]}
    data["P_regions"] = [
        [a, b, holders[a], holders[b]]
        for a, b in [(1, 34), (36, 89), (91, 144), (145, 380), (381, 454)]
    ]
    data["anchor"] = anchor()
    for side in "NP":
        counts = []
        for _, _, _, (d, e) in blocks(side):
            u, a = certify(d, e, TARGET[side])
            counts.append(len(u))
        data[side] = dict(
            blocks=len(counts), rows=sum(counts), microprice_min=TARGET[side]
        )
    return data


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")
