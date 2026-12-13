"""Integer colour identities in all 90 words, then the native guide tests."""

from itertools import combinations, permutations, product
import json
from pathlib import Path

import numpy as np

from . import collective as c
from .test_spare_rank import effect


def sign(word):
    a, b, d = word
    return (b - a) * (d - a) * (d - b) // 2


def matching(a):
    if not a:
        yield ()
        return
    for j in a[1:]:
        for other in matching([i for i in a[1:] if i != j]):
            yield ((a[0], j), *other)


def test_integers():
    words = sorted(set(permutations((1, 1, 2, 2, 3, 3))))
    ranks = list(range(6))
    eye = np.eye(90, dtype=np.int64)
    swaps = {}
    for i, j in combinations(ranks, 2):
        swaps[i, j] = eye[
            [
                words.index(w[:i] + (w[j],) + w[i + 1 : j] + (w[i],) + w[j + 1 :])
                for w in words
            ]
        ]
    b = np.array(
        [
            [
                sign([w[k] for k in ranks if k in t])
                * sign([w[k] for k in ranks if k not in t])
                for t in combinations(ranks, 3)
                if 0 in t
            ]
            for w in words
        ],
        dtype=np.int64,
    )
    h = b @ b.T
    assert np.trace(h) == 5 * 72 and np.array_equal(h @ b, 72 * b)
    # Each column has norm 6. Against a fixed partition every different
    # assignment passes with probability (12/36)^2, irrespective of sign.
    assert np.array_equal(abs(b.T @ b), 12 + 24 * np.eye(10, dtype=np.int64))
    assert all(np.array_equal(h @ s, s @ h) for s in swaps.values())
    chosen = {tuple(c.pairs(w)) for w in c.ROUND}
    assert sorted(e for row in chosen for e in row) == list(combinations(ranks, 2))
    hist = np.zeros((4, 90, 90), dtype=np.int64)
    q = np.zeros_like(eye)
    for row in matching(ranks):
        for signs in product((-1, 1), repeat=3):
            a, d, e = [eye + t * swaps[k] for t, k in zip(signs, row, strict=True)]
            z = a @ d @ e
            count = signs.count(1)
            hist[count] += z
            if count == 2:
                assert not (z @ b).any()
            if count == 3:
                assert np.trace(z @ h) == 8 * 72
                crossing = [
                    all((i in t) != (j in t) for i, j in row)
                    for t in combinations(ranks, 3)
                    if 0 in t
                ]
                assert np.array_equal(np.diag(b.T @ z @ b), 4 * 36 * np.array(crossing))
                if row in chosen:
                    q += z
    assert np.array_equal(q @ q @ b - 22 * q @ b + 96 * b, np.zeros_like(b))
    assert np.trace(q @ h) == 40 * 72
    assert np.all(np.diag(b.T @ q @ b) == 8 * 36)
    for z, u, v in zip(hist, [24, 72, 0, 24], [8, 36, 48, 28], strict=True):
        assert (z.diagonal() == v).all() and np.array_equal(z @ b, u * b)
    odd = hist[0] + hist[1]
    # Eigenvalues of 120 times the majority-odd effect away from the code.
    w = 72 * eye - h
    for root in (0, 24, 36, 40, 60):
        w = (odd - root * eye) @ w
    assert not w.any()
    # Cross-check the numerical signed representation's detector.
    swaps = c.s.Guide().signs
    compressed = c.detector(swaps)
    np.testing.assert_allclose(
        np.linalg.eigvalsh(compressed), [0.15] * 4 + [0.4], atol=1e-13, rtol=0
    )


def test_actual():
    data = json.loads(Path(c.__file__).with_suffix(".json").read_bytes())
    c.verify(c.read(), data)

    def lo(x):
        return np.linalg.eigvalsh(x)[0]

    err = 2e-5
    for row in data["occupied"]:
        assert lo(effect(row)) > 0.220 + err
    assert len(data["spare"]) == 41
    for j, row in enumerate(data["spare"]):
        assert row["count"] == j
        assert lo(effect(row["even"])) > 0.213 + err
        if j:
            q = effect(row["filled"])
            assert lo(q) > 0.499 + err
            assert lo(effect(row["both"]) - 0.2 * q) > 0.011 + 2 * err
