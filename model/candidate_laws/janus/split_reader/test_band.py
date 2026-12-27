"""Two Janus readers recover the same triplet from cuts and first deliveries."""

from collections import Counter

import numpy as np
from numpy.testing import assert_array_equal as equal

from .. import law
from ..fields.readings import decode, distance
from .splits import decompose, words


def signs(labels):
    return 1 - 2 * ((np.asarray(labels)[:, None] >> np.arange(6)) & 1)


def cut_band(graph):
    """Use only the reader's seals. Bit names and choices of sides are arbitrary."""
    metric = decompose(graph)
    assert sum(w == 1 for w in metric.values()) == 6
    labels = words(len(graph), metric, 1)
    counts = Counter(labels)
    assert Counter(counts.values()) == {5: 12, 1: 20}
    ports = sorted(x for x in counts if counts[x] == 5)
    single = [i for i, x in enumerate(labels) if counts[x] == 1]
    membership = np.equal.outer(labels, ports).astype(int)
    Z, C = signs(labels), signs(ports)
    I = np.eye(6, dtype=int)
    S = (Z.T @ Z - 80*I) // 24
    equal(Z.T @ Z, 80*I + 24*S)
    equal(abs(S), 1 - I)
    equal(S @ S, 5*I)
    # S is symmetric and traceless. Both roots occur three times.
    equal(C.T @ C, 12*I + 4*S)
    equal(Z[single].T @ Z[single], 20*I + 4*S)

    A = (C @ C.T == 2).astype(int)
    opposite = (C @ C.T == -6).astype(int)
    equal(A @ C, C @ S)
    # The received cyclic orders give twenty oriented faces. Every
    # directed edge occurs once, and majority recovers the singleton word.
    faces = [[ports.index(labels[j]) for j in graph[i]] for i in single]
    edges = Counter((a, b) for f in faces for a, b in zip(f, f[1:] + f[:1], strict=True))
    assert edges == Counter(zip(*np.nonzero(A), strict=True))
    B = np.eye(12, dtype=int)[faces].sum(axis=1)
    equal(B.T @ B, 5*np.eye(12, dtype=int) + 2*A)
    equal(np.sign(B @ C), Z[single])
    return membership, A, opposite, C, S


def check_band(A, opposite, C, S):
    """Integer coefficients of the projectors in Lean/Screen/PortGramRepairBand."""
    I = np.eye(12, dtype=int)
    J = np.ones_like(I)
    D = I - opposite
    O = A - (J - I - A - opposite)
    # P± = (D ± O/√5)/4 are rank-three projectors with A eigenvalues ±√5.
    equal(D @ D, 2*D)
    equal(D @ O, 2*O)
    equal(O @ O, 10*D)
    assert (D.trace(), O.trace()) == (12, 0)
    equal(A @ D, O)
    equal(A @ O, 5*D)
    # Complete the spectrum with the constant and five-dimensional bands.
    R = 12*I - J - 6*D
    equal(R @ R, 12*R)
    assert R.trace() == 60
    equal(A @ R, -R)
    equal(A @ J, 5*J)
    # C(I + S/√5)Cᵀ = (6 + 2√5)·4P+. Unit diagonal gives G = 4P+.
    equal(C @ C.T, 6*D + 2*O)
    equal(C @ S @ C.T, 10*D + 6*O)
    return D, O


def test_leading_triplet_from_two_books():
    _, logs, _, _ = law.run(1, law.opening(80, 2012), order=2)
    readings = []
    for reader in (0, 79):
        book = logs[reader][-1]
        names = list(book)
        graph = decode(list(book.values()))
        X, A, opposite, C, S = cut_band(graph)
        D, O = check_band(A, opposite, C, S)

        # Check the prediction from one book against each receiver's own
        # collections. Names only match seals across books.
        first = np.empty((len(names), len(names)), dtype=int)
        for i, home in enumerate(names):
            arrivals = {}
            for r, collection in enumerate(logs[home]):
                for j, seal in collection.items():
                    assert seal == book[j]
                    arrivals.setdefault(j, r)
            first[i] = [arrivals[j] for j in names]
        equal(first, [[row[j] for j in range(len(names))] for row in distance(graph)])

        # H2/20 has largest nonconstant eigenvalue (5 + √5)/10 on P+.
        # Equivalently, 10(I - H2/20) = 5I - A, the Lean repair operator.
        equal(X.T @ (first == 2) @ X, 10*np.eye(12, dtype=int) + 2*A)
        equal(X.T @ (first == 3) @ X, 6*A)
        equal(X.T @ (first == 4) @ X, 10*A)
        # Compare both Gram coefficients in the first reader's seal order.
        aligned = X[[names.index(h) for h in logs[0][-1]]]
        readings.append([aligned @ D @ aligned.T, aligned @ O @ aligned.T])
    equal(readings[0], readings[1])
