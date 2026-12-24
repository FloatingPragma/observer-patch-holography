"""Controlled openings. No target votes or packet overrides in the execution."""

import numpy as np
from ..hinge import law
from ..hinge.packet_clock.field import unfold
from ..hinge_ratio.patch import prepare


def colours(s, chart):
    start = next(iter(chart))
    colour = {int(v): k for k, v in enumerate(s.homes[start])}
    for i in chart:
        vertices = s.homes[i]
        known = {colour[x] for x in vertices if x in colour}
        if len(known) == 2:
            [last] = [int(x) for x in vertices if x not in colour]
            [colour[last]] = set(range(3)) - known
        if {colour[x] for x in vertices} != set(range(3)):
            raise ValueError("Chart cannot carry three colours")
    return colour


def prescribe(s, settled, marks, root=0):
    # Choose the preparation by inverting the tree parity check. The law
    # will still have to settle that opening toward positive votes.
    parent, order = law.tree(s, root)
    mask = marks.copy()
    initial = settled.copy()
    for layer in order[:0:-1]:
        leaves = layer[mask[layer]]
        if len(leaves):
            h, k = s.slot(leaves, parent[leaves])
            initial[h, k] *= -1
            initial[s.across[h, k], s.back[h, k]] *= -1
            np.logical_xor.at(mask, parent[leaves], True)
    if mask[root] or not np.array_equal(law.votes(s, initial) < 0, marks):
        raise ValueError("Infeasible preparation")
    return initial


def prepare_disk(s, pilot, centre, radius, turn, colour):
    base, _ = prepare(s, pilot, centre, radius, turn)
    chart = unfold(s, centre, radius, origin=(0, 0, 0, turn))
    labels = colours(s, chart)
    marks = np.zeros(s.n_corners, dtype=bool)
    for i, k in labels.items():
        marks[i] = k == colour
    if marks.sum() % 2:
        marks[next(i for i in range(len(marks)) if i not in labels)] = True
    return base, prescribe(s, base, marks)
