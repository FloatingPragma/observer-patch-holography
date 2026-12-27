"""An independent reader using only the table of relative permutations and paths."""

from functools import cache
from itertools import product

from . import relation, relation_trial
from .exact import Q, ROOT


def signed_lifts():
    """Choose positive entries along a spanning tree of the row and column graph."""
    masses = [relation_trial.relative(t, 3) for t in relation.FRAMES[0]]
    options = (Q(), Q(1)/2, (ROOT+1)/4, (ROOT-1)/4)
    roots = {v*v: v for v in options}
    fixed = {(0, 0), (0, 1), (0, 2), (1, 0), (1, 3), (2, 0), (3, 1)}
    free = [(i, j) for i, j in product(range(4), repeat=2)
            if masses[i][j] > 0 and (i, j) not in fixed]
    for signs in product((-1, 1), repeat=len(free)):
        sign = dict(zip(free, signs, strict=True))
        rows = tuple(tuple(sign.get((i, j), 1)*roots[x] for j, x in enumerate(row))
                     for i, row in enumerate(masses))
        if all(sum(x*y for x, y in zip(row, other, strict=True)) == int(i == j)
               for i, row in enumerate(rows) for j, other in enumerate(rows)):
            yield rows


LIFT, = signed_lifts()


@cache
def step(f, g, i, j):
    if f == g:
        return Q(int(i == j))
    return LIFT[i][j] if f == 0 else LIFT[j][i]


@cache
def weight(history, hidden):
    """Sum over every compatible label path. Finish separately for each last tag."""
    frames, groups = zip(*history, strict=True)
    total = Q()
    for j in groups[-1]:
        subtotal = Q()
        for path in product(*groups[:-1]):
            labels = (*path, j)
            x = Q(1)
            for k in range(1, len(frames)):
                x *= step(frames[k-1], frames[k], labels[k-1], labels[k])
            subtotal += x*x if hidden else x
        total += subtotal if hidden else subtotal*subtotal
    return total


OPEN = ((0, (1,)),)
AFTER = OPEN + ((3, (0, 2)), (0, (0, 1)))
BOTH = AFTER + ((3, (1, 3)), (0, (0, 1)))


def rates(hidden):
    p = weight(AFTER, hidden)
    return (
        p,
        weight(AFTER+((0, (0, 1)),), hidden)/p,
        weight(AFTER+((3, (0,)),), hidden)/p,
        weight(BOTH+((0, (1,)),), hidden),
        weight(BOTH+((0, (0,)),), hidden),
    )
