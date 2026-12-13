"""Unprojected plus comparison. Every one of the 3**6 colour words enters."""

from itertools import product
import json

import numpy as np
from scipy.sparse import eye

SIZE = 3**6
IDENTITY = eye(SIZE, format="csr")


def swap(a, b):
    idx = np.arange(SIZE).reshape((3,) * 6).swapaxes(a, b).ravel()
    return IDENTITY[idx]


def colour(edges, degree=(2, 2, 2), loss=0):
    # H_colour on six singles. Only the indicated one of four cross
    # comparisons is attenuated. Hold the local prices fixed.
    own = [7 * IDENTITY + 3 * swap(i, i + 1) for i in (0, 2, 4)]
    h = sum(d * c for d, c in zip(degree, own, strict=True))
    for a, b in edges:
        for i, j in product((2 * a, 2 * a + 1), (2 * b, 2 * b + 1)):
            h += (1 - loss * int((i, j) == (1, 2))) * (3 * swap(i, j) - IDENTITY)
    return h / 3


def sectors():
    # No weight is excluded. All charge multiplicities together cover 729.
    groups = {}
    for idx, word in enumerate(product(range(3), repeat=6)):
        groups.setdefault(tuple(word.count(i) for i in range(3)), []).append(idx)
    return list(groups.values())


def floor(edges, degree=(2, 2, 2), loss=0):
    h = colour(edges, degree, loss)
    blocks = []
    total = 0
    for ids in sectors():
        block = h[ids][:, ids]
        total += block.nnz
        e, v = np.linalg.eigh(block.toarray())
        blocks.append((ids, e, v))
    assert total == h.nnz
    bottom = min(e[0] for _, e, _ in blocks)
    vectors = []
    for idx, e, v in blocks:
        for col in v[:, e < bottom + 1e-9].T:
            x = np.zeros(SIZE)
            x[idx] = col
            vectors.append(x)
    ground = np.stack(vectors, axis=1)
    odd = ground
    for i in (0, 2, 4):
        odd = (odd - swap(i, i + 1) @ odd) / 2
    weight = np.linalg.eigvalsh(odd.T @ odd)
    # Weak swaps at either fixed exceptional charge plus the central direction.
    weak = sum(degree) * (3 / 4 + 1 / 60) * np.eye(3)
    for a, b in edges:
        p = np.arange(3)
        p[a], p[b] = b, a
        weak += np.eye(3)[p] - 7 * np.eye(3) / 15
    e = np.linalg.eigvalsh(weak)
    return dict(
        colour=float(bottom),
        full=float(bottom + e[0]),
        multiplicity=int(len(vectors) * sum(e < e[0] + 1e-9)),
        all_odd_range=[float(weight.min()), float(weight.max())],
    )


PATH = ((0, 1), (1, 2))


def run():
    return dict(
        apart=floor(()),
        split=floor(PATH[:1]),
        connected=floor(PATH),
        extra_middle=floor(PATH, (2, 3, 2)),
        three_each=floor(PATH, (3, 3, 3)),
        half_cross=floor(PATH, loss=0.5),
    )


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
