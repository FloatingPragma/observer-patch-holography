"""Test the long-wavelength response of repeated, coordinated pair steps."""

from fractions import Fraction
from itertools import combinations, product

import numpy as np
from scipy.sparse import csr_matrix

from . import chart, paired, motion

OLD = {(0, 1, 1): 3, (0, 2, 0): 1, (1, 1, 0): 1}
ADDED = {(0, 2, 2): 42, (1, 2, 1): 48, (2, 0, 0): 32, (0, 4, 0): 15}
NEW = {**{k: 32*v for k, v in OLD.items()}, **ADDED}
SCALE = np.array([np.sqrt(3), 1., 1.])/2


def family(step):
    i, j, k = map(abs, step)
    return int(i), int(max(j, k)), int(min(j, k))


def orbit(step):
    x, y, z = step
    return sorted({(s*x, t*j, u*k) for j, k in ((y, z), (z, y))
                   for s, t, u in product((1, -1), repeat=3)})


def stencil(rates):
    pairs = [(r, w) for step, w in rates.items() for r in orbit(step)]
    steps, weight = zip(*pairs)
    return np.array(steps), np.array(weight)


def moments(rates):
    """Second and fourth moments before division by 4 and 16 respectively."""
    steps, w = stencil(rates)
    x, y, z = (steps**2*[3, 1, 1]).T
    return tuple(map(int, np.array([x, y, x*x, y*y, x*y, y*z]) @ w))


def defect(rates):
    x, y, a, b, c, d = moments(rates)
    return x-y, a-3*c, b-3*d, c-d


def solve(columns, target):
    """Solve an independent set of at most four columns by exact elimination."""
    rows = [list(map(Fraction, r)) for r in zip(*columns, target)]
    n = len(columns)
    for k in range(n):
        pivot = next((i for i in range(k, len(rows)) if rows[i][k]), None)
        if pivot is None:
            return None
        rows[k], rows[pivot] = rows[pivot], rows[k]
        rows[k] = [v/rows[k][k] for v in rows[k]]
        for j in range(len(rows)):
            if j != k:
                rows[j] = [v-rows[j][k]*z for v, z in zip(rows[j], rows[k])]
    if any(row[-1] for row in rows[n:]):
        return None
    return tuple(rows[i][-1] for i in range(n))


def extensions():
    steps, _ = stencil(OLD)
    candidates = sorted({family(x+y) for x, y in product(steps, repeat=2)}
                        - set(OLD) - {(0, 0, 0)})
    columns = {s: defect({s: 1}) for s in candidates}
    target = tuple(-32*t for t in defect(OLD))
    for k in range(1, 5):
        answers = []
        for pick in combinations(candidates, k):
            rates = solve([columns[t] for t in pick], target)
            if rates and min(rates) > 0:
                answers.append(dict(zip(pick, rates)))
        if answers:
            return len(candidates), answers
    raise ArithmeticError("No compatible rates")


def enrolled():
    """Only permit extra displacements that can follow two previous booking edges."""
    names, _, a, b, sites = paired.bookings()
    keys, links, _ = chart.screen_patch.read()
    ordered = np.searchsorted(keys, names[np.column_stack((a, b))])
    i, j, _ = motion.survey.routes(links, ordered)
    size = len(sites)
    graph = csr_matrix((np.ones(len(i), dtype=int), (i, j)), shape=(size, size))
    graph = graph+graph.T
    start, stop = (graph @ graph).nonzero()
    half = start < stop
    start, stop = start[half], stop[half]
    steps = abs(sites[stop]-sites[start])
    steps[:, 1:] = np.sort(steps[:, 1:])[:, ::-1]
    degree = np.diff(graph.indptr).copy()
    original = int(sum(degree == 16))
    counts = []
    extra = np.zeros(len(steps), dtype=bool)
    for group in ADDED:
        keep = np.all(steps == group, axis=1)
        extra |= keep
        degree += np.bincount(np.r_[start[keep], stop[keep]], minlength=size)
        counts.append(int(sum(keep)))
    add = csr_matrix((np.ones(int(sum(extra))), (start[extra], stop[extra])), shape=graph.shape)
    extended = graph+add+add.T
    ready = degree == 42
    inside = ready & (extended @ ready.astype(int) == 42)
    template = sorted(map(tuple, stencil(NEW)[0]))
    for k in np.flatnonzero(ready):
        adjacent = extended[k].indices
        if sorted(map(tuple, sites[adjacent]-sites[k])) != template:
            raise ArithmeticError("Incomplete set of directions")
    return len(i), original, counts, int(max(degree)), int(sum(ready)), int(sum(inside))


def phase(k, h, rates=NEW):
    """Kinetic value in fixed diffusion units for an array of wave vectors."""
    directions, w = stencil(rates)
    dots = np.asarray(k) @ (directions*SCALE).T
    return 2*(np.sin(h*dots/2)**2 @ w)/h**2


def check():
    count, answers = extensions()
    if answers != [ADDED] or any(defect(NEW)):
        raise ArithmeticError("Failed completion")
    v, w = stencil(NEW)
    x, _, _, _, xy, _ = moments(NEW)
    sixth = int(sum(w*((v**2) @ [3, 1, 1])**3))
    # Resolve four equal-length directions and the axes independently.
    k = np.array([[1., 0, 0], [0, 1, 0], [0, 0, 1], [1, 1, 1],
                  [2, -3, 6], [3, 4, 0], [-4, 1, 2]])
    k /= np.linalg.norm(k, axis=1)[:, None]
    gaps = []
    for h in (.5, .25, .125, .0625):
        observed = phase(k, h)
        expansion = x/8 - xy*h*h/128
        if max(abs(observed-expansion)) > h**4*sixth/(64*720)+1e-10:
            raise ArithmeticError("Taylor bound failed")
        gaps.append(float(np.ptp(observed)))
    return dict(candidates=count, old=moments(OLD), corrected=moments(NEW),
                sixth=sixth, gaps=gaps, survey=enrolled())


if __name__ == "__main__":
    print(check())
