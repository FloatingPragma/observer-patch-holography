"""Exchange the measured lower and exterior upper. No fitted endpoint."""

from collections import Counter
from fractions import Fraction as F
from hashlib import sha256
from heapq import heappop, heappush
from itertools import pairwise

import networkx as nx
import numpy as np

from ...row_13.charged_floor.measure import template
from ...row_13.contrast_floor.measure import root
from ...row_13.released_field.complete_sphere import require


def least_current(graph, i, j):
    """Three unit augmentations. Verify the integer dual on every link."""
    y = [0] * len(graph)
    flow = Counter()
    for _ in range(3):
        distance = [float("inf")] * len(graph)
        distance[i] = 0
        heap = [(0, i)]
        previous = {}
        while heap:
            d, u = heappop(heap)
            if d != distance[u]:
                continue
            for v in graph[u]:
                cost = 1 + 2 * flow[u, v] + y[u] - y[v]
                require(cost >= 0, "Reduced cost")
                if d + cost < distance[v]:
                    distance[v] = d + cost
                    previous[v] = u
                    heappush(heap, (d + cost, v))
        y = [a + b for a, b in zip(y, distance, strict=True)]
        v = j
        while v != i:
            u = previous[v]
            flow[u, v] += 1
            flow[v, u] -= 1
            v = u
    require(
        all(sum(flow[u, v] for v in graph[u]) == 3 * ((u == i) - (u == j)) for u in graph),
        "Flow balance",
    )
    primal = sum(flow[a, b] ** 2 for a, b in graph.edges)
    dual = 3 * (y[j] - y[i]) - sum((y[b] - y[a]) ** 2 // 4 for a, b in graph.edges)
    require(primal == dual, "Integral minimum certificate")
    return primal


def transpose(g, index, i, j):
    """A signed simple path and the actual ordered exchange word."""
    if i == j:
        return [], []
    path = min(nx.all_shortest_paths(g, i, j))
    current = [(index[min(a, b), max(a, b)], 1 if a < b else -1) for a, b in pairwise(path)]
    legs = [k for k, s in current]
    steps = legs + legs[-2::-1]
    labels = list(range(len(g)))
    symbolic = Counter()
    edges = sorted(g.edges)
    for k in steps:
        a, b = edges[k]
        symbolic[k, labels[a]] -= 1
        symbolic[k, labels[b]] += 1
        labels[a], labels[b] = labels[b], labels[a]
    expected = Counter()
    for k, sign in current:
        expected[k, i] -= sign
        expected[k, j] += sign
    target = list(range(len(g)))
    target[i], target[j] = target[j], target[i]
    require(symbolic == expected and labels == target, "Telescoping current and relays")
    return current, steps


def pulses(g, m, distance, release, q, effective, excess):
    sites = release["layout"]
    core, p = sites[:-1], sites[-1]
    radius = F(release["uniform_residual_upper"])
    scale = 18 * m.den
    V = q @ m.exact[sites]
    R = m.exact.diagonal()[:, None] + m.exact.diagonal()[None, :] - 2 * m.exact
    exterior = [v for v in g if v not in core]
    index = {e: k for k, e in enumerate(sorted(g.edges))}
    paths = {}
    receipt = sha256()
    for j in exterior:
        _, first = transpose(g, index, p, j)
        for i in core:
            route, second = transpose(g, index, i, j)
            receipt.update(bytes([i, j, len(first), *first, len(second), *second]))
            K = least_current(g, i, j)
            require(1 <= K <= 9 * len(route), "Integral price and path upper bound")
            paths[i, j] = (route, K)

    pairs, outputs = [], Counter()
    for h, row in enumerate(q):
        for slot, charge in enumerate(row[:-1]):
            if charge != -3:
                continue
            post = list(row)
            post[slot], post[-1] = post[-1], post[slot]
            outputs[tuple(post)] += 1
            pairs.append((h, core[slot]))
    require(
        len(pairs) == 162 and outputs == Counter({tuple(x): 2 for x in template()}),
        "Positive assignment weights",
    )

    # Column = exterior destination. Row = input and changed weak site.
    shape = (len(pairs), len(exterior))
    direct, price, pulse, integral, free, lower = [
        np.empty(shape, dtype=object) for _ in range(6)
    ]
    for a, (h, i) in enumerate(pairs):
        for b, j in enumerate(exterior):
            route, K = paths[i, j]
            length = len(route)
            tx = sum(sign * effective[h, k] for k, sign in route)
            direct[a, b] = F(length, 2) + tx / 3
            reverse = F(length, 2) - (tx + 3 * length) / 3
            require(direct[a, b] + reverse == 0, "Opposite price on immediate reversal")
            linear = F(6 * (V[h, i] - V[h, j]), scale)
            price[a, b] = linear + F(length, 2)
            error = radius * root(F(length), up=True) / 3
            pulse[a, b] = price[a, b] - error
            require(
                pulse[a, b] <= direct[a, b] <= price[a, b] + error, "All-time pulse enclosure"
            )
            integral[a, b] = linear + F(K, 18) - radius * root(F(K), up=True) / 9
            free[a, b] = linear + F(9 * R[i, j], scale) - excess[h] / 18
            # Verify the last lower limit independently on the final ten cuts.
            y = list(q[h])
            y[core.index(i)], y[-1] = 0, -3
            D = core + [j]
            lower[a, b] = sum(yi * V[h, v] for yi, v in zip(y, D, strict=True))
            lower[a, b] += 3 * sum(
                yi * (m.exact[v, i] - m.exact[v, j]) for yi, v in zip(y, D, strict=True)
            )
            require(
                F(lower[a, b], scale)
                - F(sum(x * V[h, v] for x, v in zip(q[h], sites, strict=True)), scale)
                - excess[h] / 18
                == free[a, b],
                "Full endpoint on final cuts",
            )

    def summarize(cols):
        def stats(X):
            X = X[:, cols]
            fixed = X.sum(axis=0) / 162
            return {
                "min_event": X.min(),
                "negative_pairs": int((X < 0).sum()),
                "nonpositive_pairs": int((X <= 0).sum()),
                "words_allowing_negative": int((X.reshape(81, -1).min(axis=1) < 0).sum()),
                "fixed_destination": exterior[cols[int(fixed.argmin())]],
                "min_fixed_mean": fixed.min(),
                "destination_feedback": X.min(axis=1).sum() / 162,
                "destination_and_lower_feedback": X.reshape(81, -1).min(axis=1).sum() / 81,
            }

        return {
            "destinations": len(cols),
            "actual_direct": stats(direct),
            "at_any_wait_direct_bound": stats(pulse),
            "any_integral_terminal_bound": stats(integral),
            "arbitrary_timing_endpoint_bound": stats(free),
        }

    detached = [k for k, j in enumerate(exterior) if min(distance[j, core]) >= 2]
    all_cols = list(range(len(exterior)))
    examples = []
    for a, b in zip(*np.nonzero(direct < 0), strict=True):
        h, i = pairs[a]
        j = exterior[b]
        examples.append(
            {
                "word": h,
                "lower": i,
                "recipient": j,
                "gateway_path": min(nx.all_shortest_paths(g, i, j)),
                "change": direct[a, b],
                "at_any_wait_upper": 2 * price[a, b] - pulse[a, b],
            }
        )
    return {
        "probe": p,
        "pulse_paths_sha256": receipt.hexdigest(),
        "original_probe": summarize([exterior.index(p)]),
        "any_site": summarize(all_cols),
        "separate_cuts": summarize(detached),
        "direct_negative_trials": examples,
    }
