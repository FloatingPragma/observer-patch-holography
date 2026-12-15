"""Price lower comparisons retaining all gap-contact coherences."""

from functools import lru_cache
from itertools import combinations, product
from pathlib import Path
import json
import numpy as np
from scipy.sparse import csr_matrix
from . import shape_floor as s, electric_contact as e

OUT = Path(__file__).with_suffix(".json")
DEPTH = 8
BONUS = 5000
A_PRICE = 405320
U_PRICE = {"N": 479000, "P": 646000}


@lru_cache(maxsize=1)
def wall():
    # Charge 4 on the right faces a hard end, at gap 0 through DEPTH-1.
    x, f, adj, diag, _ = s.shapes()
    g = e.G
    bulk = s.exact_data()[0]
    idx = np.arange(len(x))
    i = idx[x[:, 3] < 24]
    j = i + 4
    assert np.all(x[j] - x[i] == [0, 0, 0, 1])
    J = csr_matrix((np.ones(len(i), int), (i, j)), shape=adj.shape)
    inner = adj - J - J.T
    assert np.all(inner.data > 0)
    d = f * e.F + g * diag - 108 * 188294
    at_end = d - 108 * BONUS
    at_end[i] -= g
    at_end[idx % 4 != 3] += g // 3
    z = np.ones((DEPTH, len(x)), int)
    assert 0 < min(d) and 0 < min(at_end)
    for step in range(5000):
        assert z.max() < 5 * 10**9 and z.min() > 0
        y = np.ascontiguousarray((inner @ z.T).T)
        y[1:, i] += z[:-1, j]
        y[:-1, j] += z[1:, i]
        y[-1, j] += bulk[i]
        y *= g
        a = (y + d - 1) // d
        a[0] = (y[0] + at_end - 1) // at_end
        if np.all(z >= a):
            assert np.all(z[-1, j] <= bulk[j])
            return z, step
        z = a
    raise ArithmeticError("no integer wall certificate")


def anchored(last):
    # Left triple of P. Beyond the truncated domain the old lower bound holds.
    positions = list(combinations(range(1, last + 1), 3))
    ids = {x: i for i, x in enumerate(positions)}
    field = np.array(positions) @ [5, 3, 1]
    out = np.array([int(x[-1] == last) for x in positions])
    edges = []
    for i, x in enumerate(positions):
        for j in range(3):
            for step in [-1, 1]:
                y = (*x[:j], x[j] + step, *x[j + 1 :])
                if y in ids:
                    edges.append((i, ids[y]))
    diag = field * e.F + 6 * e.G - out * (2 * e.G // 3)
    return e.certify(diag, edges, A_PRICE, 4000)[0]


def unshielded(side):
    r = 4 if side == "N" else 3
    counts = []
    for mask, lt, rt, (d, edges) in e.blocks(side):
        if mask[2] > 1:
            e.certify(d, edges, U_PRICE[side])
            counts.append(len(d))
            continue
        # Touching. Retain only layouts with nonzero inner field.
        nleft = 1 if lt or side == "P" else e.C
        nright = 1 if rt else e.C
        order = product(combinations(range(4 + r), r - 2), range(nleft * nright))
        keep = {}
        h = []
        for i, (low, _) in enumerate(order):
            if sum(k < r for k in low) == r - 3:
                continue
            keep[i] = len(h)
            h.append(d[i])
        t = []
        for i, j in edges:
            if i not in keep:
                continue
            if j in keep:
                t.append((keep[i], keep[j]))
            else:
                h[keep[i]] -= 3 * e.G // 2
        e.certify(h, t, U_PRICE[side])
        counts.append(len(h))
    return sum(counts)


def report():
    v, num = wall()
    return dict(
        manifest=s.report()["manifest"],
        depth=DEPTH,
        microprice_touching_per_quartet=BONUS,
        iterations=num,
        shape_count=v.shape[1],
        wall_vector_sums=v.sum(1).tolist(),
        anchor_sums=[int(anchored(m).sum()) for m in range(3, 34)],
        unshielded_rows={side: unshielded(side) for side in "NP"},
        microprice_nonzero_cut=U_PRICE,
        microprice={"N": 2 * 188294, "P": 188294 + A_PRICE},
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")
