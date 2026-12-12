"""Certify the size of the stationary weak sector on each direct seven-site tree."""

from argparse import ArgumentParser
from itertools import combinations, combinations_with_replacement, permutations
import json
from math import comb
from pathlib import Path
from random import Random

import networkx as nx
import numpy as np
import sympy as sp

from .relay import PAIRS, TRIPLES, kernel

HERE = Path(__file__).resolve().parent
# Root a branch point when there is one. The final tree is the three two-link arms.
SHAPES = [
    [(0, 1), (1, 2), (2, 3), (3, 4), (4, 5), (5, 6)],
    [(0, 1), (0, 2), (0, 3), (3, 4), (4, 5), (5, 6)],
    [(0, 1), (0, 2), (0, 3), (2, 4), (3, 5), (5, 6)],
    [(0, 1), (0, 2), (0, 3), (3, 4), (4, 5), (4, 6)],
    [(0, 1), (0, 2), (0, 3), (3, 4), (3, 5), (5, 6)],
    [(0, 1), (1, 2), (0, 3), (3, 4), (0, 5), (5, 6)],
]
M = sp.Matrix(
    [[int(set(pair).issubset(triple)) for triple in TRIPLES] for pair in PAIRS]
)
N = sp.Matrix([[int(i in triple) for triple in TRIPLES] for i in range(7)])
A = sp.Matrix([[int(i in pair) for pair in PAIRS] for i in range(7)])
B = kernel(M)
assert A * M == 2 * N and B.shape == (35, 14)
MINOR_ROWS = list(combinations(range(21), 4))
MINOR_COLS = list(combinations(range(8), 4))


def leakage(edges, gauss):
    tree = nx.DiGraph(edges)
    assert nx.is_arborescence(tree) and tree.in_degree(0) == 0
    cuts = [nx.descendants(tree, b) | {b} for _, b in edges]
    counts = sp.Matrix([[len(cut - set(t)) for cut in cuts] for t in TRIPLES])
    b = sp.symbols("b:6")
    constraints = []
    if gauss:
        for v in sorted(tree):
            if tree.degree(v) == 3:
                outgoing = sum(b[j] for j, (i, k) in enumerate(edges) if v == i)
                incoming = sum(b[j] for j, (i, k) in enumerate(edges) if v == k)
                constraints.append(outgoing - incoming - (4 if v == 0 else 0))
    solved = sp.solve(constraints, b) if constraints else {}
    free = [x for x in b if x not in solved]
    refs = [x.subs(solved) for x in b]
    field = sp.diag(*(sum(y * y for y in row) for row in counts.tolist()))
    # The double lowering cancels every opening, and the material term preserves ker M.
    assert N * B == sp.zeros(7, 14)
    for k in range(6):
        assert N * sp.diag(*counts[:, k]) * B == sp.zeros(7, 14)
    first = N * field * B
    assert first.rank() == 6
    survivors = B * kernel(first)
    survivors *= sp.ilcm(*(sp.denom(x) for x in survivors))
    assert survivors.shape == (35, 8) and survivors.rank() == 8
    affine = M * (field - 2 * sp.diag(*(counts * sp.Matrix(refs)))) * survivors
    constant = affine.subs(dict.fromkeys(free, 0))
    linear = [affine.diff(x) for x in free]
    # A second field calculation enumerates squared readings at two nonuniform settings.
    for point in (list(range(len(free))), [-2, 1, -3, 0, 5, 2][: len(free)]):
        bias = [x.subs(dict(zip(free, point))) for x in refs]
        measured = sp.diag(
            *(sum((y - z) ** 2 for y, z in zip(row, bias)) for row in counts.tolist())
        )
        assert N * measured * B == first
        assert M * measured * survivors == constant + sum(
            (a * m for a, m in zip(point, linear)), sp.zeros(21, 8)
        )
    coeff = np.asarray([k.tolist() for k in [constant, *linear]], dtype=np.int64)
    for a, basis in zip(coeff, [constant, *linear], strict=True):
        assert sp.Matrix(a) == basis
    return coeff, list(map(str, refs))


def determinant_values(values, rows, cols):
    a, b, c, d = rows
    x, y, z, w = cols

    def minor(i, j, k, last):
        return (
            values[:, i, k] * values[:, j, last] - values[:, i, last] * values[:, j, k]
        )

    return (
        minor(a, b, x, y) * minor(c, d, z, w)
        - minor(a, b, x, z) * minor(c, d, y, w)
        + minor(a, b, x, w) * minor(c, d, y, z)
        + minor(a, b, y, z) * minor(c, d, x, w)
        - minor(a, b, y, w) * minor(c, d, x, z)
        + minor(a, b, z, w) * minor(c, d, x, y)
    )


def insert(record, row, prime):
    r = row % prime
    while np.any(r):
        column = np.flatnonzero(r)[0]
        lead = int(r[column])
        if column not in record:
            record[column] = (r * pow(lead, -1, prime)) % prime
            return True
        r = (r - lead * record[column]) % prime
    return False


def independent_check(values, choices):
    # Expand each retained determinant as 24 signed products. Verify full rank
    # independently by eliminating below the diagonal of the square table.
    i = np.array([MINOR_ROWS[k // 70] for k in choices])
    j = np.array([MINOR_COLS[k % 70] for k in choices])
    size = len(choices)
    check = np.zeros((size, size), dtype=np.int64)
    for p in permutations(range(4)):
        inversions = sum(p[a] > p[b] for a, b in combinations(range(4), 2))
        check += (-1) ** inversions * np.prod(values[:, i, j[:, p]], axis=2)
    assert check.shape == (size, size)
    check %= 101
    det = 1
    for k in range(size):
        row = k + int(np.flatnonzero(check[k:, k])[0])
        if row != k:
            check[[k, row]] = check[[row, k]]
            det = -det
        lead = int(check[k, k])
        det = det * lead % 101
        factor = check[k + 1 :, k, None] * pow(lead, -1, 101)
        check[k + 1 :] = (check[k + 1 :] - factor * check[k]) % 101
    assert det
    return det


def certificate(edges, gauss=True):
    coeff, refs = leakage(edges, gauss)
    d = len(coeff) - 1
    grid = np.array(
        [
            [1] + [r.count(i) for i in range(d)]
            for r in combinations_with_replacement(range(d + 1), 4)
        ]
    )
    assert len(grid) == comb(d + 4, 4)
    assert np.max(abs(coeff)) < 10**5
    values = np.einsum("ik,kjl->ijl", grid, coeff) % 101
    # The sampler only chooses witnesses. Failing to reach full rank is an error.
    rng = Random(3440)
    pivots, choices = {}, []
    for _ in range(50000):
        key = rng.randrange(len(MINOR_ROWS) * len(MINOR_COLS))
        rows = MINOR_ROWS[key // 70]
        cols = MINOR_COLS[key % 70]
        if insert(pivots, determinant_values(values, rows, cols), 101):
            choices.append(key)
        if len(choices) == len(grid):
            break
    assert len(choices) == comb(d + 4, 4)
    det = independent_check(values, choices)
    return dict(
        tree=edges,
        gauss=gauss,
        opening_in_whole_charges=refs,
        double_lowering_rank=6,
        remaining_columns=8,
        free_parameters=d,
        full_quartic_dimension=len(choices),
        minor_ids=choices,
        determinant_mod_101=det,
        minimum_additional_rank=4,
        maximum_stationary_dimension=4,
    )


def all_trees():
    graph = [nx.Graph(e) for e in SHAPES]
    trees = [
        g for g in nx.nonisomorphic_trees(7) if max(dict(g.degree()).values()) <= 3
    ]
    assert len(trees) == len(graph) == 6
    assert all(sum(nx.is_isomorphic(g, t) for g in graph) == 1 for t in trees)
    results = [certificate(e) for e in SHAPES]
    # Relax Gauss on the three-arm example. At all six offsets 1/2,
    # the additional rank is three.
    coeff, _ = leakage(SHAPES[-1], False)
    assert sp.Matrix(2 * coeff[0] + sum(coeff[1:])).rank() == 3
    return dict(
        upper_triples=TRIPLES,
        lowering_rows=PAIRS,
        lowering_rank=M.rank(),
        doublets=B.cols,
        order="Minor ID = 70 times zero-based lexicographic row-set index plus column-set index.",
        graph_check="All unlabelled seven-vertex trees with maximum degree three.",
        direct_trees=results,
        laboratory_tree_six_unconstrained_half_offsets={
            "additional_rank": 3,
            "central_gauss_deficit_in_whole_charges": "5/2",
        },
    )


if __name__ == "__main__":
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("--verify", action="store_true")
    args = cli.parse_args()
    result = json.dumps(all_trees(), indent=2) + "\n"
    if args.verify:
        assert result == (HERE / "seven.json").read_text()
        print("Verified all six direct tree bounds and their quartic certificates.")
    else:
        print(result, end="")
