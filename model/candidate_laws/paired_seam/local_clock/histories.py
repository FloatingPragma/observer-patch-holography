"""Exact support of the ordered first-pass count response on complete small spheres."""

from collections import Counter
from math import hypot, pi

import numpy as np

from ...reciprocal_seam_v5.spheres import PINS, preparation
from ..cell import weights
from .ordered import Visit, transfer


def enrollment(level):
    """Reuse the wiring, bilateral flags and ballot priorities. Verify the local order."""
    board = preparation(level)
    graph, back, rows = (board[key] for key in ("neighbors", "reverse", "primary_rows"))
    ballot = np.ascontiguousarray(rows[:, 14:22]).view("<u8").ravel()
    if len(set(ballot)) != len(graph):
        raise ValueError("Nonunique ballots")
    expected = np.ascontiguousarray(rows[:, 8:14]).view("<u2")
    measured = np.zeros_like(expected)
    depth = [0] * len(graph)
    offers = []
    for i, neighbours in enumerate(graph):
        for slot, raw in enumerate(neighbours):
            j, reverse = int(raw), int(back[i, slot])
            if graph[j, reverse] != i or back[j, reverse] != slot:
                raise ValueError("Nonreciprocal wiring")
            if ballot[i] > ballot[j] and (rows[i, 7] >> slot) & (rows[j, 7] >> reverse) & 1:
                offers.append((int(ballot[i]), int(ballot[j]), i, slot, j, reverse))
    edges = []
    for _, _, i, slot, j, reverse in sorted(offers, reverse=True):
        depth[i] = depth[j] = 1 + max(depth[i], depth[j])
        measured[i, slot] = measured[j, reverse] = depth[i]
        edges.append((i, j))
    # The archived labels can contain gaps. They constrain the order at a
    # common endpoint and do not prescribe the shortest parallel schedule.
    if not (
        np.array_equal(expected, expected[graph, back])
        and np.array_equal(expected != 0, measured != 0)
        and np.array_equal(expected[:, :, None] < expected[:, None, :],
                           measured[:, :, None] < measured[:, None, :])
    ):
        raise ValueError("Priority reconstruction disagrees with the booking")
    return len(graph), edges


def advance(n, edges, *, align):
    """Map each source to a bit set of possible pulse counts at each receiver.

    Each term is positive when the exchange probability is strictly between
    zero and one. Isolated alignment pulses affect the angle, never the weight.
    """
    sources = [{i: 1} for i in range(n)]
    depth = [0] * n
    extra = 0
    for x, y in edges:
        next_depth = 1 + max(depth[x], depth[y])
        merged = {}
        for site in (x, y):
            count = next_depth - depth[site] if align else 1
            extra += count - 1
            for source, mask in sources[site].items():
                merged[source] = merged.get(source, 0) | (mask << count)
            depth[site] = next_depth
        sources[x] = sources[y] = merged
    return sources, extra


def histories(n, edges, source):
    """Independent enumeration by pulse count with exact multiplicities for one source."""
    counts = [Counter() for _ in range(n)]
    counts[source][0] = 1
    for x, y in edges:
        joint = counts[x] + counts[y]
        counts[x] = counts[y] = Counter({k + 1: v for k, v in joint.items()})
    return counts


def witness(n, edges, x, y):
    """Compare two independent ways to compute the signed count response.

    One pulse of pi/4 gives equal weight to crossing and staying. A
    history with k exposures hence has exactly weight 2**(-k).
    """
    counts = histories(n, edges, x)[y]
    word = [Visit(i, j, pi / 4) for i, j in edges]
    signal = sum(v / 2**k for k, v in counts.items())
    contrasts = {}
    for block, (cost, _, _) in weights().items():
        rate = 2 * hypot(cost, 1)
        total = sum(v * np.exp(1j * k * rate * pi / 4) / 2**k for k, v in counts.items())
        matrix = transfer(range(n), word, x, block)[y]
        singular = np.linalg.svd(matrix, compute_uv=False)
        if np.max(abs(singular - [signal, abs(total), abs(total)])) > 1e-11:
            raise ValueError("Count prediction disagrees with route enumeration")
        contrasts[block] = float(abs(total) / signal)
    return {"from": x, "to": y, "multiplicities": dict(counts),
            "signal": signal, "visibility": contrasts}


def census(level):
    n, edges = enrollment(level)
    original, _ = advance(n, edges, align=False)
    aligned, extra = advance(n, edges, align=True)
    if any(old.keys() != new.keys() for old, new in zip(original, aligned, strict=True)):
        raise ValueError("Alignment changed reachability")
    if any(len(set(row.values())) != 1 or next(iter(row.values())).bit_count() != 1
           for row in aligned):
        raise ValueError("Residual spread in the aligned construction")
    mixed = [(x, y) for y, row in enumerate(original)
             for x, mask in row.items() if mask.bit_count() > 1]
    result = {
        "level": level, "sha256": PINS["levels"][str(level)]["archive"],
        "homes": n, "contacts": len(edges), "reachable": sum(map(len, original)),
        "different_counts": len(mixed), "added_local_pulses": extra,
    }
    if mixed:
        x, y = min(mixed)
        result["example"] = witness(n, edges, x, y)
    return result
