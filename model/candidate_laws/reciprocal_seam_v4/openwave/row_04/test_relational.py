"""Small exact singlet checks and a charge-balanced 200-holder embedding."""

from itertools import product
import json
from pathlib import Path

import numpy as np
import pytest

from ...runner import check
from . import relational as m


def test_receipt():
    d = json.loads(Path(m.__file__).with_suffix(".json").read_bytes())
    check(m.read(), d)
    e = d["exterior"]
    assert (e["component"], e["available"]) == (5068, 4828)
    assert e["held_colours"] == 2 * d["active"] == 400
    assert e["held_lowers"] == 200 and d["within_four_lower"] > 0.99643
    assert d["control"]["determinant_phase"] == [0, -1]
    assert d["control"]["symmetric_phase"] == [1, 0]


@pytest.mark.parametrize("n", [3, 4])
def test_gram_and_decoder(n):
    pairs, words, a = m.columns(n)
    assert all(w.count(1) == w.count(2) == w.count(3) == n for w in words)
    b = np.array([[int(j in s) for s in pairs] for j in range(n)])
    gram = a.T @ a
    np.testing.assert_array_equal(
        6 * gram, gram[0, 0] * (3 * np.eye(len(pairs), dtype=int) + b.T @ b + 1)
    )
    vals, v = np.linalg.eigh(gram)
    lift = a @ ((v / np.sqrt(vals)) @ v.T)
    np.testing.assert_allclose(lift.T @ lift, np.eye(len(pairs)), atol=1e-13, rtol=0)
    lookup = {w: i for i, w in enumerate(words)}
    for j in range(n - 1):
        row = [lookup[w[:j] + (w[j + 1], w[j]) + w[j + 2 :]] for w in words]
        perm = [
            pairs.index(tuple(sorted(k + (k == j) - (k == j + 1) for k in s)))
            for s in pairs
        ]
        np.testing.assert_array_equal(gram[perm], gram[:, perm])
        turned = (lift + 1j * lift[row]) / (1 + 1j)
        np.testing.assert_allclose(
            turned,
            (lift + 1j * lift[:, perm]) / (1 + 1j),
            atol=1e-13,
            rtol=0,
        )


def test_common_colour_and_local_determinant():
    n = 3
    pairs, words, a = m.columns(n)
    # An independent SU(3) generator check on all nine physical slots.
    for src, dst in product((1, 2, 3), repeat=2):
        if src == dst:
            continue
        out = {}
        for w, c in zip(words, a, strict=True):
            for i, x in enumerate(w):
                if x == src:
                    key = w[:i] + (dst,) + w[i + 1 :]
                    out[key] = out.get(key, 0) + c
        assert all(not row.any() for row in out.values())
    # Three active sites carry no local determinant, on any coherent input.
    control = {}
    for w, c in zip(words, a, strict=True):
        if len(set(w[:3])) == 3:
            control[w[3:]] = control.get(w[3:], 0) + m.alternating(w[:3]) * c
    assert control and all(not row.any() for row in control.values())
