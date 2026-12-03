"""Free release of a triangular colour singlet into multi-gateway registered collars."""

import argparse
from functools import lru_cache
from itertools import combinations
import json
from math import comb
from pathlib import Path

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import expm_multiply
from scipy.special import jv

from ..openwave.row_01.collider_field import distances, fixtures
from ..openwave.row_26.level13_material_probe import graph
from .colour_binding import sign

OUT = Path(__file__).with_name("colour-release.json")
TIMES = (1, 4, 16)
SHOTS = 1 << 30


def emit(f):
    adj = [set(ns) for ns in graph(f, 1)]
    interior = sorted(set(range(12)).difference(f["cells"][0]["mouths"]))
    return next(
        s
        for s in combinations(interior, 3)
        if all(j in adj[i] for i, j in combinations(s, 2))
    )


def first_moments(f, radius, limit):
    adj = [set(ns) for ns in graph(f, radius)]
    face = emit(f)
    partner = f["partner_index"]
    floor = distances(adj, range(12 * partner, 12 * (partner + 1)))

    @lru_cache(None)
    def steps(s):
        inside = sum(j in adj[i] for i, j in combinations(s, 2))
        boundary = sum(len(adj[i]) for i in s) - 2 * inside
        remaining = sum(floor[q] for q in s)
        moves = [(s, 17 * boundary + 2 * inside, remaining)]
        for i, u in enumerate(s):
            for v in adj[u].difference(s):
                t = (*s[:i], v, *s[i + 1 :])
                moves.append(
                    (tuple(sorted(t)), -sign(t), remaining - floor[u] + floor[v])
                )
        return moves

    column = {face: 1}
    found = {}
    for k in range(1, limit + 1):
        new = {}
        for state, value in column.items():
            for dest, transition, minimum_remaining in steps(state):
                if minimum_remaining <= limit - k:
                    new[dest] = new.get(dest, 0) + transition * value
        column = {s: v for s, v in new.items() if v}
        local = sorted(
            (s, v) for s, v in column.items() if all(i // 12 == partner for i in s)
        )
        face_receipts = [
            (s, v) for s, v in local if all(j in adj[i] for i, j in combinations(s, 2))
        ]
        for label, records in (
            ("all_three_local", local),
            ("all_three_on_a_face", face_receipts),
        ):
            if records and label not in found:
                s, v = records[0]
                found[label] = {
                    "first_order": k,
                    "port_triple": [i % 12 for i in s],
                    "matrix_element_of_doubled_H": v,
                    "number_of_nonzero_outcomes_at_first_order": len(records),
                }
        if len(found) == 2:
            break
    return found


def index(a, b, c):
    return a + b * (b - 1) // 2 + c * (c - 1) * (c - 2) // 6


def indexed_operator(adj):
    n = len(adj)
    # Each basis vector carries three occupied addresses in ascending order.
    a, b, c = np.asarray(
        [(x, y, z) for z in range(n) for y in range(z) for x in range(y)], np.int32
    ).T
    labels = [a, b, c]
    rows = np.arange(comb(n, 3), dtype=np.int32)
    assert np.array_equal(index(a, b, c), rows)
    neighbors = np.full((n, 6), -1, dtype=np.int32)
    degree = np.array([len(x) for x in adj], dtype=np.int32)
    adjacent = np.zeros((n, n), dtype=bool)
    for i, js in enumerate(adj):
        neighbors[i, : len(js)] = sorted(js)
        adjacent[i, js] = True
    inside = adjacent[a, b].astype(int) + adjacent[a, c] + adjacent[b, c]
    boundary = degree[a] + degree[b] + degree[c] - 2 * inside
    diag = 8.5 * boundary + inside
    ii, jj, weights = [rows], [rows], [diag]
    for pos, u in enumerate(labels):
        left, right = [labels[k] for k in range(3) if k != pos]
        for neighbor in neighbors.T:
            replacement = neighbor[u]
            valid = (replacement >= 0) & (replacement != left) & (replacement != right)
            x, y, z = [
                label[valid] if k != pos else replacement[valid]
                for k, label in enumerate(labels)
            ]
            inverted = (x > y) ^ (x > z) ^ (y > z)
            first = np.minimum(np.minimum(x, y), z)
            last = np.maximum(np.maximum(x, y), z)
            middle = x + y + z - first - last
            ii.append(rows[valid])
            jj.append(index(first, middle, last))
            weights.append(inverted.astype(float) - 0.5)
    h = coo_matrix(
        (np.concatenate(weights), (np.concatenate(ii), np.concatenate(jj))),
        shape=(len(rows), len(rows)),
    ).tocsr()
    assert (h - h.T).nnz == 0 and np.all(boundary >= 9)
    return h, labels, adjacent


def fly(f, radius, rng, times=TIMES):
    # H lies in [72,162] here. Sum Chebyshev propagation on that fixed spectral enclosure.
    adj = graph(f, radius)
    h, (a, b, c), adjacent = indexed_operator(adj)
    x = np.zeros(h.shape[0])
    x[index(*emit(f))] = 1
    catch = (
        (a // 12 == f["partner_index"])
        & (b // 12 == f["partner_index"])
        & (c // 12 == f["partner_index"])
    )
    receiver = np.flatnonzero(catch)
    face = (
        adjacent[a[receiver], b[receiver]]
        & adjacent[b[receiver], c[receiver]]
        & adjacent[a[receiver], c[receiver]]
    )
    center, span = 117, 45
    h.setdiag(h.diagonal() - center)
    h.data /= span
    z = span * max(times)
    cutoff = max(z + 100, int(np.ceil(z + 13 * np.cbrt(z))))
    orders = np.arange(cutoff + 1)
    weights = np.array(
        [(2 - (orders == 0)) * ((-1j) ** orders) * jv(orders, span * t) for t in times]
    )
    # Geometric bound on Bessel tail once n > z, by a contour estimate.
    exponent = np.arccosh((cutoff + 1) / z)
    tail = (
        2
        * np.exp(z * np.sinh(exponent) - (cutoff + 1) * exponent)
        / (1 - np.exp(-exponent))
    )
    assert tail < 2e-14
    previous = x
    present = h @ x
    amplitudes = (
        weights[:, :1] * previous[receiver] + weights[:, 1:2] * present[receiver]
    )
    for k in range(2, cutoff + 1):
        previous, present = present, 2 * (h @ present) - previous
        amplitudes += weights[:, k : k + 1] * present[receiver]
    if radius == 1:
        control = expm_multiply((-1j * span * times[0]) * h, x)
        assert np.max(abs(control[receiver] - amplitudes[0])) < 1e-11
    out = []
    for t, v in zip(times, amplitudes):
        probs = np.abs(v) ** 2
        p_all = float(probs.sum())
        p_face = float(probs[face].sum())
        # Round the probability far below the single-shot resolution.
        p_all = round(p_all, 20)
        p_face = round(p_face, 20)
        draws = rng.multinomial(SHOTS, [p_face, p_all - p_face, 1 - p_all])
        out.append(
            {
                "exposure": t,
                "p_any_three_in_partner": p_all,
                "p_three_on_one_partner_face": p_face,
                "simulated_three_on_one_face": int(draws[0]),
                "simulated_three_on_other_ports": int(draws[1]),
            }
        )
    return {
        "ports": len(adj),
        "sector_dimension": len(x),
        "shots_per_exposure": SHOTS,
        "Chebyshev_order": cutoff,
        "exact_series_tail_norm_bound": float(tail),
        "receiving_station": f["cells"][f["partner_index"]]["offset"],
        "receipts": out,
    }


def measure():
    data = []
    rng = np.random.default_rng(2026120291)
    for i, (meta, f) in enumerate(fixtures()):
        data.append(
            {
                **meta,
                "source_face": emit(f),
                "long_release": fly(
                    f, 2, np.random.default_rng(2026120292), (32, 64, 128, 256, 512)
                )
                if i == 2
                else None,
                "integer_moment_limit": 20,
                "initial_moments": {r: first_moments(f, r, 20) for r in (1, 2, 3)},
                "free_release": {
                    r: fly(f, r, rng) for r in ((1, 2) if i in (0, 2) else ())
                },
            }
        )
    return {
        "construction": "Six archived source pairs with all collar gateways retained. Source emits a supplied antisymmetric RGB word. On two representative fixtures the Partner counts all three stocks and reads which local ports were occupied. All times are exchange exposures.",
        "fixtures": data,
    }


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--verify", action="store_true")
    args = cli.parse_args()
    value = json.dumps(measure(), separators=(",", ":"), allow_nan=False)
    if args.verify:
        if json.loads(value) != json.loads(OUT.read_bytes()):
            raise ValueError("Released three-stock readings differ")
        print(
            "Verified exact receiver moments for six birth geometries and two finite-time release panels."
        )
    else:
        print(value)
