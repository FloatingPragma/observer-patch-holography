"""Implement oriented loop phases with one reusable difference register."""

from collections import defaultdict

import numpy as np


def reports(data):
    """Use only the two measured planes, with the same opposed orientation convention."""
    x, y, z = data.optics.T
    result = []
    for arm, ordinate in enumerate((y-z, y+z)):
        slots = data.terminals[:, arm]
        row = np.column_stack((x, ordinate))
        table = np.zeros((len(data.labels), 2))
        table[slots] = row
        np.testing.assert_allclose(table[slots], row, atol=1e-8, rtol=0)
        result.append(table[slots])
    return result


def phases(data, origin):
    first, second = reports(data)
    x, y, z = origin
    first = first-[x, y-z]
    second = second-[x, y+z]
    i, j = data.edges.T

    def local(q):
        return (q[i, 0]*q[j, 1]-q[j, 0]*q[i, 1])/2

    def send(q, peer):
        # The zero register is cyclically shifted by the signed difference.
        raw = 2*(q[j, 1]-q[i, 1])
        letter = np.rint(raw).astype(int)
        if set(letter) != set(range(-2, 3)) or max(abs(raw-letter)) > 1e-7:
            raise ValueError("Unresolved planar difference")
        written = letter % 5
        read = (written+2) % 5-2
        if np.any((written-letter) % 5):
            raise ValueError("The inverse leaves a record")
        return read*peer[i, 1]/8

    left, right = local(first), local(second)
    mixed = send(second, first)-send(first, second)
    return np.column_stack((mixed, (left-right)/2, (left+right)/2))


def rectangles(data):
    """Single-step rectangles annihilate any sum of separate edge phases."""
    near = defaultdict(set)
    for i, j in data.edges[data.count == 1]:
        near[i].add(j)
        near[j].add(i)
    loops = []
    for i, adjacent in near.items():
        for j in adjacent:
            if j <= i:
                continue
            for k in near[j]:
                if k <= i:
                    continue
                for l in near[k] & adjacent:
                    if l > j and len(set(data.terminals[[i, j, k, l]].ravel())) == 4:
                        loops.append((i, j, k, l))
    rows = np.array(sorted(loops))
    if not len(rows):
        raise ValueError("No direct test of the mixed area")
    marks = data.terminals[rows]
    changed = (marks != np.roll(marks, -1, axis=1))
    if (np.any(changed.sum(axis=2) != 1) or
            np.any(changed == np.roll(changed, -1, axis=1))):
        raise ValueError("Not an alternating rectangle")
    x = data.positions[rows]
    area = np.cross(x, np.roll(x, -1, axis=1)).sum(axis=1)/2
    np.testing.assert_allclose(abs(area), np.tile([.5, 0, 0], (len(rows), 1)), atol=1e-10)
    return dict(count=len(rows), example=data.reports[rows[0]].tolist())
