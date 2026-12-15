"""Returns of three compact, separately tagged triples after free flight."""

from fractions import Fraction as Q
from itertools import pairwise
import json
from math import prod
from pathlib import Path

import numpy as np
from scipy.linalg import cholesky_banded
from scipy.sparse import csr_matrix, diags

from ...dynamics import _layers

OUT = Path(__file__).with_suffix(".json")
G = np.pi / 4
DURATION = 21
MARGIN = 22
DISTANCE = 24
UNIT = 10_000


def chart():
    data = json.loads(OUT.with_name("front_gap.json").read_bytes())
    edges = list(pairwise(data["holders"][1:]))
    order = sorted(range(len(edges)), key=data["priorities"][1:].__getitem__)
    slots = np.zeros(len(order), int)
    for j, group in enumerate(_layers([edges[k] for k in order]), 1):
        slots[[order[i] for i in group]] = j
    assert tuple(slots[-11:]) == (2, 3, 4, 2, 1, 4, 3, 2, 1, 2, 3)
    return data, slots


def cone(slots, duration):
    # Grow the full support of every packed triple, in either time direction.
    start = np.arange(len(slots) - 1)
    live = np.r_[slots, 0]
    left, right = start.copy(), start + 2
    for step in range(abs(duration)):
        count = step % 7 + 1 if duration > 0 else 7 - step % 7
        left -= live[left - 1] == count
        right += live[right] == count
    return dict(
        width=int(max(right - left) + 1),
        reach=int(max(max(start - left), max(right - start - 2))),
    )


def shapes(n, width):
    # Lexicographically sorted. j labels the weak position in occupied order.
    i, a, b, j = np.indices((n, width, width, 3)).reshape(4, -1)
    k = (0 < a) & (a < b) & (i + b < n)
    return np.stack((i[k], (i + a)[k], (i + b)[k], j[k]), axis=1)


def diagram(slots, width):
    n = len(slots) + 1
    table = shapes(n, width)
    idx = np.arange(len(table))
    stride = np.array([3 * n * n, 3 * n, 3, 1])
    key = table @ stride
    packed = idx[table[:, 2] - table[:, 0] == 2]
    active = np.r_[slots, 0]
    gates = []
    for step in range(1, 8):
        work = []
        for j in range(3):
            pos = table[:, j]
            # Adjacent positives in the same group are even.
            right = idx[active[pos] == step]
            if j < 2:
                touching = table[right, j + 1] == pos[right] + 1
                pair = right[touching & (table[right, 3] == j)]
                right = right[~touching]
            else:
                pair = right[:0]
            i = np.r_[right, pair]
            target = (
                key[i] + np.r_[np.full(len(right), stride[j]), np.ones(len(pair), int)]
            )
            k = np.minimum(key.searchsorted(target), len(table) - 1)
            keep = key[k] == target
            work.append((i[keep], k[keep]))
        gates.append(work)
    return table, packed, gates


def returns(model, incoming, weak, steps):
    table, packed, gates = model
    # One cluster's electric squares relative to the right outgoing field.
    cuts = np.full((len(table), 3), 1)
    cuts[np.arange(len(table)), table[:, 3]] = weak
    after = incoming + np.cumsum(cuts, axis=1)
    jump = after**2 - (after - cuts) ** 2
    price = -(jump * table[:, :3]).sum(axis=1) / 108
    eye = np.ones(len(table), complex)
    layers = []
    for turns in gates:
        layer = diags(np.exp(-1j * price), format="csr")
        for i, j in turns:
            d = (price[i] - price[j]) / 2
            w = np.sqrt(G**2 + d**2)
            s = np.sin(w) / w
            z = eye.copy()
            z[i] = np.exp(1j * (d - G)) * (np.cos(w) - 1j * d * s)
            z[j] = np.exp(-1j * (d + G)) * (np.cos(w) + 1j * d * s)
            off = 1j * G * np.exp(-1j * G) * s
            flip = csr_matrix(
                (
                    np.r_[off * np.exp(1j * d), off * np.exp(-1j * d)],
                    (np.r_[j, i], np.r_[i, j]),
                ),
                shape=layer.shape,
            )
            layer = (diags(z, format="csr") + flip) @ layer
        layers.append(layer)
    v = csr_matrix(
        (np.ones(len(packed)), (packed, np.arange(len(packed)))),
        shape=(len(table), len(packed)),
    )
    w = v
    for k in range(steps):
        for layer in layers:
            v = layer @ v
        yield w.conj().T @ v
        for layer in reversed(layers):
            w = layer.conj().T @ w
        yield w.conj().T @ v


def ceiling(x):
    h = x.conj().T @ x
    i, j = h.nonzero()
    band = int(max(i - j))
    b = np.stack([np.pad(h.diagonal(-k), (0, k)) for k in range(band + 1)])

    def positive(c):
        a = -b
        a[0] += c * c
        try:
            cholesky_banded(a, lower=True)
            return True
        except np.linalg.LinAlgError:
            return False

    lo, hi = 0, UNIT + 1
    while hi > lo + 1:
        mid = (lo + hi) // 2
        if positive(mid / UNIT):
            hi = mid
        else:
            lo = mid
    # Factor with an extra 1e-4 margin and bound the infinity norm
    # of the residual on the band. No dependence on small singular gaps.
    a = -b
    a[0] += ((hi + 1) / UNIT) ** 2
    ell = cholesky_banded(a, lower=True)
    for k in range(band + 1):
        for j in range(band + 1 - k):
            a[k, j:] -= ell[k + j, : len(a[k]) - j] * ell[j, : len(a[k]) - j].conj()
    assert np.max(np.abs(a)) * (2 * band + 1) < 1e-9
    return hi + 2


def orders(side):
    for minority in range(3):
        e = 0 if side == "N" else -3
        row = []
        for rank in range(3):
            w = 0 if (rank == minority) == (side == "N") else -3
            row.append((rank, e, w))
            e += w + 2
        assert e == 0
        yield row


def prove(numbers, limit):
    # Exact LDL elimination of 7*limit I minus the overlap comparison.
    m = [
        [7 * limit - 1 if i == j else -numbers[abs(i - j) - 1] for i in range(7)]
        for j in range(7)
    ]
    for j in range(7):
        assert m[j][j] > 0
        for r in range(j + 1, 7):
            for k in range(j + 1, 7):
                m[r][k] -= m[r][j] * m[j][k] / m[j][j]


def report():
    data, slots = chart()
    cones = [cone(slots, t) for t in (DURATION, -DURATION)]
    assert all(c["reach"] < MARGIN and 2 * c["reach"] < DISTANCE for c in cones)
    model = diagram(slots, max(c["width"] for c in cones))
    results = {}
    norms = {}
    for side, limit in (("N", 490), ("P", 460)):
        rows = []
        for row in orders(side):
            for rank, e, w in row:
                key = (rank, e, w)
                if key in norms:
                    continue
                a = 3 * (MARGIN + rank * (DISTANCE + 3))
                b = 3 * (454 - MARGIN - (2 - rank) * (DISTANCE + 3))
                norms[key] = [ceiling(x[a:b, a:b]) for x in returns(model, e, w, 3)]
            nums = [prod(norms[k][j] for k in row) for j in range(6)]
            prove([Q(n, UNIT**3) for n in nums], Q(limit, 1000))
            rows.append(nums)
        results[side] = dict(maximum_thousandths=limit, products=rows)
    return dict(
        manifest=data["manifest"],
        boundary_holders=[data["holders"][i] for i in (1, 456)],
        gaps=DISTANCE,
        wall=MARGIN,
        cones=cones,
        scale=UNIT,
        bounds=[
            dict(rank=k[0], incoming=k[1], weak=k[2], norms=v) for k, v in norms.items()
        ],
        results=results,
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")
