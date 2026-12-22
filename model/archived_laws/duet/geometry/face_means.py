"""Exact price responses at fixed marginal clock rates. See SOURCE.md."""

from itertools import combinations
import json
from math import exp
from pathlib import Path

from sympy import Matrix, ZZ
from sympy.polys.matrices import DomainMatrix

from .. import candidate
from ..receipts import same
from .source import F

RECEIPT = Path(__file__).with_suffix(".json")


def constraints(mesh, face):
    pairs = list(combinations(range(20), 2))
    index = {p: i for i, p in enumerate(pairs)}
    edges = {tuple(sorted(p)) for p in mesh.pair.tolist()}
    adjacent = [int(p in edges) for p in pairs]
    homes = [[int(h in p) for p in pairs] for h in range(20)]
    inside = [int(set(p).issubset(face)) for p in pairs]
    diagonal = [int(i and not a) for i, a in zip(inside, adjacent, strict=True)]
    through = [a * b for a, b in zip(diagonal, homes[13], strict=True)]
    one = [int(p == (10, 13)) for p in pairs]
    assert sum(inside) == 10 and sum(diagonal) == 5 and sum(through) == 2
    assert through[index[10, 13]] == 1

    # At nonadjacent placements neither payment can give a reunion.
    harmonic = []
    for a, b in pairs:
        if (a, b) in edges:
            continue
        row = [0] * len(pairs)
        for i, j in ((a, b), (b, a)):
            for h in range(20):
                if tuple(sorted((i, h))) in edges:
                    row[index[tuple(sorted((j, h)))]] -= 1
        assert sum(row) == -6
        row[index[a, b]] = 6
        harmonic.append(row)
    assert len(harmonic) == 160
    readers = Matrix([diagonal, inside, through, one])
    result = {}
    for label, sites, size in [("five", face, 24), ("all", range(20), 10)]:
        rows = harmonic + [[1] * 190, adjacent] + [homes[h] for h in sites]
        matrix = DomainMatrix.from_list(rows, ZZ).to_sparse()
        basis = matrix.nullspace().to_Matrix()
        assert basis.shape == (size, 190)
        assert (Matrix(rows) * basis.T).is_zero_matrix
        effects = readers * basis.T
        pair_rank = effects[:2, :].rank()
        if label == "five":
            assert pair_rank == 2 and effects[:3, :].rank() == 3
        else:
            assert pair_rank == 1 and not effects[0, :].is_zero_matrix
            assert 4095 * effects[0, :] == 1448 * effects[1, :]
        nested = effects.extract([3, 2, 0], range(size))
        assert nested.rank() == 3
        # Each one of the five diagonals can change independently.
        diagonal_rows = basis.extract(range(size), [i for i, a in enumerate(diagonal) if a])
        assert diagonal_rows.rank() == 5
        result[label] = dict(
            dimensions=size,
            diagonal_and_inside_rank=pair_rank,
            nested_rank=3,
            individual_diagonals_rank=5,
        )
    return dict(fixed_means=result, all_means_diagonal_fraction="1448/4095")


def collect():
    if not __debug__:
        raise RuntimeError("Run with Python assertions enabled")
    mesh = candidate.graph()[0]
    p = exp(candidate.BETA * (candidate.GAMMA - 3))
    z = exp(-candidate.BETA / 2)
    # The mixed difference of the two-ready response, in order 00,10,01,11.
    gain = p * p * (1 - z) ** 2
    assert abs(p * p - 2 * p * p * z + p * p * z * z - gain) < 1e-14 and gain > 0
    return constraints(mesh, F) | dict(joint_clock_gain=gain)


def verify():
    result = collect()
    if not same(result, json.loads(RECEIPT.read_text())):
        raise ValueError("Joint clock certificate changed")
    return result


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2))
