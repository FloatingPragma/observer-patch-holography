"""Verify the representation and selection rules by integer character sums."""

from itertools import permutations, product
import json

import numpy as np

from . import spectrum_bound as s


def test_character_rules():
    # Characters by counting fixed words, independently of the sweep.
    group = np.array(list(permutations(range(6))))
    names = s.SHAPES
    counts = {k: np.zeros(len(group), dtype=int) for k in names}
    full = np.zeros(len(group), dtype=int)
    for w in product(range(3), repeat=6):
        fixed = np.all(np.asarray(w)[group] == w, axis=1)
        full += fixed
        pop = [w.count(j) for j in range(3)]
        if pop == sorted(pop, reverse=True):
            counts["".join(str(x) for x in pop if x)] += fixed
    chars = np.array([s.specht_traces(k, counts) for k in names])
    # Positive degree and unit norm for virtual characters imply irreducibility.
    assert np.all(chars[:, 0] > 0)
    assert np.array_equal(chars @ chars.T, 720 * np.eye(7, dtype=int))
    assert np.array_equal((chars @ full) @ chars, 720 * full)
    assert np.array_equal(chars[0], np.ones(720, dtype=int))

    # For site 0, the dimension of the space of allowed maps is the
    # character inner product on permutations fixing the site.
    keep = group[:, 0] == 0
    sub = chars[:, keep]
    overlap = np.array(
        [[len(s.restriction(a) & s.restriction(b)) for b in names] for a in names]
    )
    assert np.array_equal(sub @ sub.T, 120 * overlap)
    assert np.array_equal(np.diag(overlap), [1, 2, 2, 2, 1, 3, 1])

    # V is the permutation space minus constants. Check the exterior
    # square and the two inequivalent nontrivial factors at a fixed site.
    v = np.sum(group == np.arange(6), axis=1) - 1
    square = np.take_along_axis(group, group, axis=1)
    v2 = np.sum(square == np.arange(6), axis=1) - 1
    assert np.array_equal(chars[1], v)
    assert np.array_equal(2 * chars[3], v * v - v2)
    w = sub[1] - 1
    factors = np.stack((sub[0], w, sub[3] - w))
    assert np.array_equal(factors @ factors.T, 120 * np.eye(3, dtype=int))


def test_integer_upper():
    data = s.read()
    assert data == json.loads(s.OUT.read_bytes())
    assert data["degree"] == 1 + sum(map(sum, data["extra_roots"].values())) == 296
    assert 3 + 2 * (data["degree"] - 1) == 593
