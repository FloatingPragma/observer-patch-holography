"""One large spacing and a remaining close pair in the interrupted CCL release."""

from itertools import combinations
import json
from math import floor, ceil, pi, sqrt
from pathlib import Path

import numpy as np

from . import work_order

OUT = Path(__file__).with_suffix(".json")
LEFT, RIGHT = 184, 258
START = (220, 221, 222)
SHIFTS = ((211, 217, 218), (212, 218, 219))
ERROR = 2e-8
SCALE = 10**9


def rotations(change):
    """Remove the full electric diagonal on the left of each two-word visit."""
    d = change / 216
    g = pi / 4
    h = np.hypot(g, d)
    t = 1j * g * np.sin(h) / h
    u = np.cos(h) + 1j * d * np.sin(h) / h
    a, b = np.exp(-1j * (g + d)), np.exp(-1j * (g - d))
    return a * u, a * t, b * t, b * u.conjugate()


def prepare(left, right, times, electric=True):
    # Three lower positions in charged rank order. Each has its own block
    # of strictly increasing triples in combinatorial number system order.
    x, y, z = (
        right - np.array(list(combinations(range(right - left + 1), 3))).T[::-1, ::-1]
    )
    n = len(x)
    assert np.all((x < y) & (y < z))
    assert np.array_equal(
        (x - left)
        + (y - left) * (y - left - 1) // 2
        + (z - left) * (z - left - 1) * (z - left - 2) // 6,
        np.arange(n),
    )
    pos = np.tile(np.stack((x, y, z), axis=1), (3, 1))
    lower = np.repeat(np.arange(3), n)
    charge = 1 - 4 * (lower[:, None] == np.arange(3))
    cut = -3 + np.cumsum(charge, axis=1) - charge
    slopes = cut**2 - (cut + charge) ** 2
    assert np.all(slopes.sum(axis=1) == -7)
    # Drop only a constant, shared by every charge order.
    rungs = np.sum(slopes * (pos - 221), axis=1)
    price = rungs if electric else np.zeros_like(rungs)
    phase = np.exp(-1j * price / 108)
    layers = []
    for layer in range(7):
        ops, odd = [], []
        for r in range(3):
            x = pos[:, r]
            live = times[x] == layer
            if r < 2:
                pair = live & (pos[:, r + 1] == x + 1)
                live &= ~pair
                odd.append(np.flatnonzero(pair & (lower != r) & (lower != r + 1)))
                u = np.flatnonzero(pair & (lower == r))
                ops.append((u, u + n))
            u = np.flatnonzero(live & (x < right))
            j = x[u] - left
            v = u + (1, j, j * (j - 1) // 2)[r]
            ops.append((u, v))
        blocks = []
        for u, v in ops:
            labels, inverse = np.unique(price[v] - price[u], return_inverse=True)
            coefficients = rotations(labels)
            blocks.append((u, v, *(a[inverse, None] for a in coefficients)))
        edges = []
        if times[left - 1] == layer:
            edges.append(np.flatnonzero(pos[:, 0] == left))
        if times[right] == layer:
            edges.append(np.flatnonzero(pos[:, 2] == right))
        layers.append((np.hstack(odd), blocks, edges))
    return pos, rungs, phase, layers


def visit(v, phase, layer):
    odd, blocks, _ = layer
    v[odd, 3:] *= -1j
    for u, w, a, b, c, d in blocks:
        p, q = v[u], v[w]
        v[u], v[w] = a * p + b * q, c * p + d * q
    v *= phase[:, None]


def bounds(v, loss, complement=False):
    gram = v.conj().T @ v
    if complement:
        gram = np.eye(3) - gram
    val, vec = np.linalg.eigh(gram)
    assert np.linalg.norm(gram - (vec * val) @ vec.conj().T) < 1e-12
    assert np.linalg.norm(vec.conj().T @ vec - np.eye(3)) < 1e-12
    return [
        floor(SCALE * max(0, sqrt(max(0, val[0] - ERROR)) - loss) ** 2),
        ceil(SCALE * (sqrt(max(0, val[-1] + ERROR)) + loss) ** 2),
    ]


def price_record(amplitude, err):
    return [
        floor(SCALE * max(0, amplitude - err) ** 2),
        ceil(SCALE * (amplitude + err) ** 2),
    ]


def run(times, electric=True):
    pos, rungs, phase, layers = prepare(LEFT, RIGHT, times, electric)
    near = np.flatnonzero(np.max(np.diff(pos, axis=1), axis=1) < 20)
    one = np.flatnonzero(
        (np.max(np.diff(pos, axis=1), axis=1) >= 20)
        & (np.min(np.diff(pos, axis=1), axis=1) <= 2)
    )
    start = np.flatnonzero((pos == START).all(axis=1))
    v = np.zeros((len(pos), 6), complex)
    v[start, :] = np.hstack([np.eye(3)] * 2)
    loss = np.zeros(2)
    rows = [dict(peak_upper=0, stops={}) for _ in range(2)]
    for n in range(1, 421 if electric else 99):
        layer = layers[(n - 1) % 7]
        for ix in layer[2]:
            for k in (0, 1):
                loss[k] += 1.58 * np.linalg.norm(v[ix, 3 * k : 3 * k + 3])
        visit(v, phase, layer)
        for k, row in enumerate(rows):
            block = v[:, 3 * k : 3 * k + 3]
            err = loss[k] + ERROR
            prob = bounds(block[near], err, True)
            if prob[1] > row["peak_upper"]:
                row.update(peak_upper=prob[1], peak_write=n)
            if n in (98, 350, 420):
                entry = dict(
                    error_upper=ceil(SCALE * err),
                    gap=prob,
                    also_close=bounds(block[one], err),
                )
                if electric:
                    x = block[one, 1]  # CLC, sharp at G
                    delta = rungs[one] - rungs[start[1]]
                    for name, which in (("lower", delta < 0), ("higher", delta > 0)):
                        entry[name] = price_record(np.linalg.norm(x[which]), err)
                    if n == 98:
                        charges = 1 - 4 * (
                            np.arange(3)
                            == np.repeat(np.arange(3), len(pos) // 3)[:, None]
                        )
                        prefix_sum = ((work_order.END - pos) * charges).sum(axis=1)
                        entry["CLC_means"] = {
                            name: round(
                                float(
                                    abs(block[:, 1]) ** 2
                                    @ (observable - observable[start[1]])
                                ),
                                8,
                            )
                            for name, observable in (
                                ("delta_rungs", rungs),
                                ("delta_S", prefix_sum),
                            )
                        }
                        entry["translated_CLC"] = []
                        for sites in SHIFTS:
                            y = np.flatnonzero((pos == sites).all(axis=1))[1]
                            entry["translated_CLC"].append(
                                dict(
                                    delta_rungs=int(rungs[y] - rungs[start[1]]),
                                    probability=price_record(abs(block[y, 1]), err),
                                )
                            )
                row["stops"][str(n)] = entry
    return dict(zip(("even", "odd"), rows, strict=True))


def read():
    holders, times, manifest = work_order.chart()
    return dict(
        manifest=manifest,
        holders=[holders[i] for i in START],
        translated_holders=[[holders[i] for i in sites] for sites in SHIFTS],
        scale=SCALE,
        native=run(times),
        no_electric=run(times, False),
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(read(), indent=2) + "\n")
