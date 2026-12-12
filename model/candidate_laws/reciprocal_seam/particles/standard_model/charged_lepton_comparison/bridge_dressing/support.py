"""Bound the number of distinct diagonal lines in a common five- or seven-site weak frame."""

from argparse import ArgumentParser
from collections import Counter
from itertools import combinations, combinations_with_replacement, product
import json
from pathlib import Path

import sympy as sp


HERE = Path(__file__).resolve().parent


def incidence(n, k):
    words = list(combinations(range(n), k))
    tests = list(combinations(range(n), k - 1))
    return words, sp.Matrix(
        [[int(set(test) <= set(word)) for word in words] for test in tests]
    )


def full_support(B):
    # Over the complex numbers a subspace contains a vector nonzero on
    # every coordinate iff no coordinate vanishes on the whole subspace.
    basis = B.nullspace()
    return bool(basis) and all(any(v[i] for v in basis) for i in range(B.cols))


def links():
    words, L = incidence(6, 2)
    tested = Counter()
    accepted = Counter()
    for k in range(1, 6):
        for choice in combinations(range(15), k):
            tested[k] += 1
            counts = Counter(i for j in choice for i in words[j])
            # A sum of just one nonzero coefficient cannot vanish.
            if min(counts.values()) == 1:
                continue
            if full_support(L[:, choice]):
                assert k == 4 and sorted(counts.values()) == [2] * 4
                accepted[k] += 1
    assert accepted == {4: 45}
    return dict(examined=dict(tested), accepted=dict(accepted))


def patterns():
    # Every active letter lies in four triples or in at least six.
    # With six active letters the unique complementary triple has the
    # opposite amplitude, so each letter occurs in exactly half the words.
    possible = {}
    for n in (6, 7):
        cases = []
        for size in range(1, 12):
            for degree in combinations_with_replacement((4, 6, 7, 8, 9), n):
                if sum(degree) != 3 * size:
                    continue
                if n == 6 and any(2 * d != size for d in degree):
                    continue
                cases.append((size, degree))
        possible[n] = cases
    assert possible[6] == [(8, (4,) * 6)]
    assert possible[7] == [
        (10, (4,) * 6 + (6,)),
        (11, (4,) * 6 + (9,)),
        (11, (4,) * 5 + (6, 7)),
    ]
    return possible


def certificate():
    words, L = incidence(7, 3)
    assert L.rank() == 21
    # Any three disjoint pairs on six active positions are related by
    # renaming letters. Retain the complement of their eight transversals.
    first = set(product(range(2), range(2, 4), range(4, 6)))
    removed = [i for i, t in enumerate(words) if t in first]
    keep = [i for i, t in enumerate(words) if t not in first]
    assert len(removed) == 8 and len(keep) == 27
    assert full_support(L[:, removed])
    H = L[:, keep]
    V = sp.Matrix.hstack(*H.nullspace())
    assert V.shape == (27, 6) and V.rank() == 6 and H * V == sp.zeros(21, 6)
    assert all(t.is_integer for t in V)
    # Evaluate each homogeneous quadratic monomial on every row of V.
    terms = list(combinations_with_replacement(range(6), 2))
    Q = sp.Matrix([[row[i] * row[j] for i, j in terms] for row in V.tolist()])
    rows = Q.T.rref()[1]
    assert len(rows) == 21
    minor = Q[rows, :].det(method="domain-ge")
    assert minor
    # Distinct diagonal lines can occupy the eight words and one
    # nonempty subset of the remaining words under a supplied diagonal.
    left = L[:, removed].nullspace()[0]
    vectors = sp.zeros(35, 2)
    for i, v in zip(removed, left, strict=True):
        vectors[i, 0] = v
    for i, v in zip(keep, V[:, 0], strict=True):
        vectors[i, 1] = v
    D = sp.diag(*(1 if i in removed else 2 for i in range(35)))
    assert vectors.rank() == 2 and L * vectors == sp.zeros(21, 2)
    assert D * vectors == vectors * sp.diag(1, 2)
    return dict(
        removed=[words[i] for i in removed],
        remaining=[words[i] for i in keep],
        basis=[[int(v) for v in row] for row in V.tolist()],
        monomials=terms,
        minor_rows=rows,
        determinant=int(minor),
        two_lines_with_supplied_diagonal=[
            [int(v) for v in row] for row in vectors.tolist()
        ],
    )


def verify():
    words, L = incidence(5, 2)
    triples = list(combinations(range(10), 3))
    assert len(triples) == 120 and all(L[:, p].rank() == 3 for p in triples)
    square = [(0, 1), (1, 2), (2, 3), (0, 3)]
    assert all(
        full_support(L[:, [i for i, p in enumerate(words) if (p in square) == use]])
        for use in (True, False)
    )
    return dict(
        five_independent_triples=len(triples),
        link_survey=links(),
        possible_degrees_before_parity_and_edge_count=patterns(),
        seven=certificate(),
    )


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true")
    serialized = json.dumps(verify(), indent=2) + "\n"
    if parser.parse_args().verify:
        assert serialized == (HERE / "support.json").read_text()
        print("Verified the weak incidence, link survey and quadratic minor.")
    else:
        print(serialized, end="")
