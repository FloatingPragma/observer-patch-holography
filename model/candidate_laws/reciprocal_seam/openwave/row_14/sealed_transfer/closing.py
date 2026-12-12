"""Follow the same weak swaps with the measured OW-13 closing programmes."""

from fractions import Fraction as F

import networkx as nx
import numpy as np

from ...row_13.uniform_release.measure import END, columns, require


def closing(c, graph, tree, E, B, q, gradient, drives, records, detector):
    before, after = records
    sites = before["layout"]
    p = sites[-1]
    paths = columns(graph, tree, END)
    powers = {u: END.index(u) for u in END}

    # Sparse multiplication avoids thousands of zero times rational products.
    def transform(rows):
        entries = [[(int(j), int(row[j])) for j in np.flatnonzero(row)] for row in rows]

        def apply(array):
            return np.stack(
                [
                    sum(sign * array[..., j] for j, sign in seq)
                    if seq
                    else np.zeros(array.shape[:-1], dtype=object)
                    for seq in entries
                ],
                axis=-1,
            )

        return apply

    curl, seams, cuts = transform(c.C.T), transform(c.C), transform(c.D)
    # A path specific to each sharp answer. Leave the address record intact.
    # E and B below first describe the undisturbed input after the ten waits.
    E, B = E.copy(), B.copy()
    for _ in range(10):
        B -= curl(E) / (3 * c.area)
        E += seams(B) * F(1, 3)

    def norm(e, b):
        return sum(e * e) + sum(c.area * b * b) - sum(curl(e) * b) / 3

    total = F()
    changes = []
    n = 0
    for t, i in enumerate(sites[:-1]):
        a, z = sorted([powers[i], powers[p]])
        block = detector["comparisons"][f"{END[a]},{END[z]}"]
        require(
            nx.shortest_path(tree, END[a], END[z]) == block["path"], "Registered transposition"
        )
        col = paths[a] - paths[z]
        impulse = drives[:, a] - drives[:, z]
        e = col.astype(object)
        b = np.zeros(len(c.area), dtype=object)
        for k in range(11):
            e += impulse[k]
            if k < 10:
                b -= ((e @ c.C) / c.area) * F(1, 3)
                e += (b @ c.C.T) * F(1, 3)
        require(
            norm(e - gradient[a] + gradient[z], b) == F(block["unit_squared_norm"]),
            "Registered displacement including magnetic part",
        )
        factor = 3 if i == END[a] else -3
        for h in np.flatnonzero(q[:, t] == -3):
            v = np.zeros(len(graph), dtype=object)
            v[sites] = q[h]
            v[i], v[p] = v[p], v[i]
            u, w = E[h] + factor * e, B[h] + factor * b
            require(np.array_equal(cuts(u), v), "Charged group, exterior lower")
            price = norm(u, w) / 18
            total += price
            n += 1
            changes.append(price - norm(E[h], B[h]) / 18)
    require(
        n == 162 and sum(changes) / n == total / n - F(before["released_work"]),
        "Work on every conversion",
    )
    initial = F(before["released_work"])
    floor = F(after["minimum_gradient"])
    # Norm(U^k r_in + r_out - r_in) <= 2 radius_in + radius_out.
    margin = (
        2 * F(before["uniform_residual_upper"]) + F(after["uniform_residual_upper"])
    ) ** 2 / 18
    require(floor <= total / n <= floor + margin, "All-wait output interval")
    return {
        "initial": initial,
        "mean_final": total / n,
        "change": total / n - initial,
        "decreasing_events": sum(x < 0 for x in changes),
        "events": n,
        "all_wait_change": [floor - initial, floor + margin - initial],
    }
