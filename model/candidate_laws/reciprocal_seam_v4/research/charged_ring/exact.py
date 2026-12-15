"""Exact chart calculation in the parent's cyclotomic field, independent of the fit."""

import numpy as np

from ....reciprocal_seam.coupled import joint_structure as cell
from .frames import relabel

F = cell.FIELD


def key(a):
    return tuple(x for row in a.to_list() for x in row)


def verify():
    projectors, opposite = cell.turns()
    h = [cell.direct_sum(c, -w) for c, w in projectors]
    index = {key(v): i for i, v in enumerate(h)}
    turns = [cell.pulse(projectors[q], -12)*cell.pulse(projectors[p], 12)
             for p, q in enumerate(opposite)]
    colour = []
    operators = []
    for p, u in enumerate(turns):
        v = turns[opposite[p]]
        perm = tuple(index[key(u*m*v)] for m in h)
        route = relabel(perm)
        block = u.to_list()
        colour.append([row[:3] for row in block[:3]])
        operators.append(cell.matrix([
            [block[3+i%2][3+j%2] if route[j//2] == i//2 else 0 for j in range(10)]
            for i in range(10)]))

    identity = cell.matrix(np.eye(10, dtype=int).tolist())
    uniform = cell.matrix([[int(i % 2 == j % 2) for j in range(10)]
                            for i in range(10)]).scalarmul(F.one/5)
    total = sum(operators[1:], operators[0])
    lowest, highest = -3*(1+cell.ROOT), 3*(cell.ROOT-1)
    p = (identity.scalarmul(F(2))-total)*(identity-uniform)
    p = p.scalarmul(F.one/(2-lowest))
    assert p*p == p and cell.trace(p) == F(2)
    assert (uniform*p).is_zero_matrix and cell.trace(uniform) == F(2)
    assert total == (p.scalarmul(lowest)+uniform.scalarmul(highest)
                     +(identity-p-uniform).scalarmul(F(2)))
    assert p[:2, :2] == cell.matrix([[1, 0], [0, 1]]).scalarmul(F.one/5)

    # Compress on the first frame. Its projection has squared length 1/5.
    spin = []
    for turn in operators:
        assert turn*p == p*turn
        spin.append((p*turn)[:2, :2].scalarmul(F(5)))
    # Axes of the actual three-level rotations, with their common norm retained.
    axes = []
    for j in range(3):
        a, b = (j+2) % 3, (j+1) % 3
        pieces = [(spin[i]-spin[opposite[i]]).scalarmul(r[a][b]-r[b][a])
                  for i, r in enumerate(colour)]
        axes.append(sum(pieces[1:], pieces[0]))
    scale = cell.trace(axes[0]*axes[0])
    assert scale != F.zero
    for j, v in enumerate(axes):
        assert cell.trace(v) == F.zero
        for k, w in enumerate(axes):
            assert cell.trace(v*w) == (scale if j == k else F.zero)
        for i, u in enumerate(spin):
            terms = [w.scalarmul(colour[i][k][j]) for k, w in enumerate(axes)]
            assert u*v*spin[opposite[i]] == sum(terms[1:], terms[0])
    return dict(rank=2, orthogonal_axes=3, conjugations=36)
