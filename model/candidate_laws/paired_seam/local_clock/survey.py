"""Infer contacts from one early count comparison and a short-window guarantee."""

from math import isfinite

import numpy as np

from .sectors import responses


def tag_tables(panel, exposure):
    """The source sees the layout. There are no detector pulses in this survey."""
    homes = panel.layout.homes
    pairs = [(x, y, exposure) for x in homes for y in homes if x != y]
    if panel.layout.ring:
        answers = responses(panel, pairs)
    else:
        answers = [panel.direct(homes.index(x), homes.index(y), t) for x, y, t in pairs]
    rows = {x: {} for x in homes}
    for (x, y, _), matrix in zip(pairs, answers, strict=True):
        rows[x][y] = float(matrix[2, 2])
    return rows


def intervene(panel, sender, receiver, exposure, pulse):
    """Apply a forward pulse only after an empty (or a full) first count.

    Repeat the local count before propagation. Each final local number
    leaves a uniform reference in its own sector, including the two
    single occupations. Keep all outcomes of both interrogations.
    """
    x, y = (panel.layout.homes.index(home) for home in (sender, receiver))
    local = panel.joint(x, x, 0, pulse, 0)
    outbound = panel.joint(x, y, exposure, 0, 0)
    weights = outbound.sum(axis=0)
    answers = []
    for selected in (0, 2):
        source = weights.copy()
        source[selected] = 0
        source += local[:, selected]
        answers.append((outbound / weights) @ source)
    return np.array(answers)


def recover(rows, error=0.0):
    """Find all enrolled neighbours, assuming at least one per home and the early window.

    Every exact edge signal has at least 9/11 of the largest remote magnitude,
    and every nonedge at most 1/9. Classify only when half the maximum is
    resolved. Each row may use its own exposure and tag normalization.
    """
    if not (0 <= error <= 1 and len(rows) >= 2):
        raise ValueError("Invalid uncertainty or incomplete survey")
    edges = {}
    for x, row in rows.items():
        if row.keys() != rows.keys() - {x} or not all(
            isfinite(v) and abs(v) <= 1 + 1e-12 for v in row.values()
        ):
            raise ValueError("Invalid signed comparisons")
        high = max(map(abs, row.values()))
        if high <= 3 * error:
            raise ValueError("No resolved remote signal")
        neighbours = []
        for y, value in row.items():
            low_ratio = max(0, abs(value) - error) / (high + error)
            high_ratio = (abs(value) + error) / (high - error)
            if low_ratio > 0.5 and high_ratio >= 9 / 11:
                neighbours.append(y)
            elif high_ratio >= 0.5 or low_ratio > 1 / 9:
                raise ValueError("Ambiguous signal or outside the early window")
        if not 1 <= len(neighbours) <= 3:
            raise ValueError("Incompatible with the enrolled carrier")
        edges[x] = tuple(sorted(neighbours))
    if any(x not in edges[y] for x in edges for y in edges[x]):
        raise ValueError("Inconsistent reciprocal reports")
    return edges


def expansion(panel, order):
    """Independent derivatives of every two-tag comparison in the transport frame.

    Traces of successive commutators with diagonal number tags. Normalized by
    their measured initial variance. No path lengths enter the calculation.
    """
    values = np.empty((order + 1, panel.n, panel.n))
    h = panel.transport
    for x, tag in enumerate(panel.z.T):
        current = panel.operators(x)[2].tocsr()
        norm = tag @ tag
        for k in range(order + 1):
            values[k, :, x] = current.diagonal() @ panel.z / norm
            if k < order:
                current = (h @ current - current @ h) * (1 / (k + 1))
    # (-i)^k from density evolution. Odd orders vanish by reality.
    values[2::4] *= -1
    return values
