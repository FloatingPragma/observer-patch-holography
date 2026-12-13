"""All real static openings of three occupied weak positions on a four-site tree."""

from collections import Counter
from itertools import combinations, permutations, product
import json
from pathlib import Path

import sympy as sp

from model.candidate_laws.reciprocal_seam.electric import swap_term

ROOT = Path(__file__).resolve().parent
SITES = (0, 1, 2, 3)
WORDS = tuple(permutations(SITES, 2))  # hole, minority charge
TREES = {"path": ((0, 1), (1, 2), (2, 3)), "star": ((0, 1), (0, 2), (0, 3))}
V, U, L = 0, 4, 5
WORD_SPACE = sp.eye(12)


def material(tree):
    """Both charge sectors use the same matter and occupancy comparisons."""
    total = sp.zeros(12)
    current = sp.zeros(12)
    for n, (h, i) in enumerate(WORDS):
        for a, b in tree:
            trans = {a: b, b: a}
            m = WORDS.index((trans.get(h, h), trans.get(i, i)))
            total[m, n] -= 2
            total[n, n] += 2 + 32*int(h in (a, b))
        inputs = [V if j == h else U if j == i else L for j in SITES]
        for j in SITES:
            q = swap_term(inputs[j], U)
            if q.right != L:
                continue
            outputs = inputs.copy()
            outputs[j] = q.left
            assert q.flux == 3 and q.amplitude == 1
            current[WORDS.index((h, outputs.index(L))), n] += 1
    lowering = sp.Matrix([[int(k == h) for h, _ in WORDS] for k in SITES])
    assert current == lowering.T*lowering-WORD_SPACE
    assert current.T*current == WORD_SPACE+lowering.T*lowering
    assert lowering*total*sp.Matrix.hstack(*lowering.nullspace()) == sp.zeros(4, 8)
    return total


def common_segments(tree, root):
    path = {root: set()}
    while len(path) < 4:
        for a, b in tree:
            if a in path and b not in path:
                path[b] = path[a] | {(a, b)}
            elif b in path and a not in path:
                path[a] = path[b] | {(a, b)}
    return {(i, j): len(path[i] & path[j]) for i, j in WORDS}


def options(overlap, h):
    """All possible supports of a simultaneous invariant space at one hole."""
    free = tuple(i for i in SITES if i != h)
    yield (), ()
    triple = []
    for i, j in combinations(free, 2):
        k, = set(free)-{i, j}
        diff = overlap[j, k]-overlap[i, k]
        triple.append((i, j, diff))
        # Two supported words must have identical neutral cost as well.
        if not diff:
            yield (i, j), ((i, j, 0),)
    yield free, tuple(triple)


def potentials(choices):
    """Solve s_i-s_j=delta; retain a free common constant in each connected component."""
    constraints = [eq for _, group in choices for eq in group]
    base = [None]*4
    group = [None]*4

    def assign(i, value, anchor):
        if base[i] is not None:
            return base[i] == value
        base[i], group[i] = value, anchor
        for a, b, diff in constraints:
            if i == a and not assign(b, value-diff, anchor):
                return False
            if i == b and not assign(a, value+diff, anchor):
                return False
        return True

    for i in SITES:
        if base[i] is None and not assign(i, 0, i):
            return None
    return tuple(base), tuple(group)


def local_space(choices, base):
    columns = []
    for h, (support, _) in enumerate(choices):
        if not support:
            continue
        test = sp.Matrix([[1 for _ in support], [base[i] for i in support]])
        for vector in test.nullspace():
            word = sp.zeros(12, 1)
            for i, x in zip(support, vector, strict=True):
                word[WORDS.index((h, i))] = x
            columns.append(word)
    return sp.Matrix.hstack(*columns) if columns else sp.zeros(12, 0)


def step(block, generator):
    actions = generator*block
    outside = sp.Matrix.hstack(*block.T.nullspace())
    directions = (outside.T*actions).nullspace()
    return block*sp.Matrix.hstack(*directions) if directions else sp.zeros(12, 0)


def classify(name, root):
    tree = TREES[name]
    h0 = material(tree)
    overlap = common_segments(tree, root)
    tallies = Counter()
    survivors = Counter()
    supports = []
    for case in product(*(options(overlap, h) for h in SITES)):
        tallies["support_lists"] += 1
        offsets = potentials(case)
        if offsets is None:
            continue
        tallies["compatible"] += 1
        base, group = offsets
        w = local_space(case, base)
        if w.cols < 3:
            continue
        tallies["at_least_three_before_motion"] += 1
        # Adding any constant per supported hole does not change this first test.
        # The remaining free offsets of the neutral work have exactly that form.
        assert all(len({group[i] for i in support}) <= 1 for support, _ in case)
        neutral = h0+sp.diag(*(base[i] for h, i in WORDS))
        w1 = step(w, neutral)
        tallies[f"motion_dimension_{w1.cols}"] += 1
        if w1.cols < 3:
            continue
        costs = sp.symbols("s:4")
        s = [b+costs[c] for b, c in zip(base, group, strict=True)]
        gaps = []
        for row, (h, i) in enumerate(WORDS):
            if any(w1[row, :]):
                j, k = sorted(set(SITES)-{h, i})
                gaps.append(sp.expand(s[i]-s[j]-s[k]-2*overlap[j, k]))
        if len(set(gaps)) == 1:
            survivors["common_shift"] += 1
        else:
            assert name == "star" and root == 0 and group == (0, 1, 1, 1)
            assert base == (0,)*4
            # The only nonconstant candidate has no support on minority site 0.
            # Its neutral offset is a common scalar through every further test.
            assert all(not any(w[row, :]) for row, (h, i) in enumerate(WORDS) if i == 0)
            w2 = step(w1, neutral)
            assert w2.cols < 3
            supporters = [list(part) for part, _ in case]
            supports.append(dict(support=supporters, dimensions=[w.cols, w1.cols, w2.cols]))
            survivors["second_motion_exclusion"] += 1
    return dict(graph=name, root=root, tests=dict(tallies), verdicts=dict(survivors),
                nonconstant=supports)


def compute():
    return [classify(name, root) for name in TREES for root in (0, 1)]


if __name__ == "__main__":
    print(json.dumps(compute(), indent=2))
