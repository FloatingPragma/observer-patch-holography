"""Cross-check the fourth moment obstruction in records, directed algebra and oscillator algebra."""

from collections import Counter
from fractions import Fraction
from itertools import permutations

import numpy as np
import pytest
import sympy as sp

from ...janus_carry.trial import neighbours
from . import fourth, law, reader


def test_ordering():
    # Unnormalized ladder basis. Four operations on levels 0..3 cannot hit the cutoff.
    a = sp.zeros(9)
    b = sp.zeros(9)
    for k in range(8):
        a[k, k+1] = k+1
        b[k+1, k] = 1
    x, p = (a+b)/sp.sqrt(2), (a-b)/(sp.I*sp.sqrt(2))
    symbols = [x, p]
    cross = sp.zeros(9)
    for i, j, k, l in set(permutations((0, 0, 1, 1))):
        cross += symbols[i]*symbols[j]*symbols[k]*symbols[l]/6
    ordered = x**4+p**4+2*cross-4*(x*x+p*p)+2*sp.eye(9)
    assert (ordered-4*b*b*a*a)[:, :4] == sp.zeros(9, 4)


@pytest.mark.parametrize("passes", [0, 1, 2])
def test_local_columns(passes):
    near = neighbours(1)
    rings, faces, index = reader.surface(near)
    x, y, scale = fourth.pair_columns(faces, passes)
    seed = (14897000, 16500100, 16700100)[passes]
    logs = law.settle(1, seed, passes=passes)
    # The columns use the sorted (destination, origin) order, independently of slot order.
    entries = {}
    for h, row in enumerate(near):
        first = logs[h][0].reply.word
        relative = reader.launch(logs[h][:2])
        for k, j in enumerate(row):
            entries[index[h, j], index[j, h]] = (relative[k], first[k].x, first[k].w)
    signs = np.array([entries[key] for key in sorted(entries)]).T[:1 if not passes else 3].ravel()
    assert len(signs) == x.shape[1]
    for h, log in enumerate(logs):
        local = [index[h, j] for j in near[h]]
        slots = reader.slots(near, h, [len(rings[f]) for f in local])
        for k, coeff in enumerate((x, y)):
            measured = reader.measure(log, 4+2*(passes+k), slots, passes=passes)
            assert [v*scale for v in measured] == (coeff[local] @ signs).tolist()
    assert {h for h, _ in rings[1]} & {h for h, _ in rings[2]} == {0, 3}


@pytest.mark.parametrize("passes", [0, 1, 2])
def test_all_differences(passes):
    counts = Counter(fourth.survey(passes))
    assert sorted(counts.values()) == [60, 60]
    for (r2, z), m in zip(sorted(counts), [(1, 1), (2, 2), (5, 3)][passes], strict=True):
        assert r2 > 1
        assert fourth.excluded(r2, z) == bool(passes)
        assert not fourth.excluded(r2, z, m)
        if m > 1:
            assert fourth.excluded(r2, z, m-1)


def test_radial_moment_by_enumeration():
    from itertools import product

    # A nonspherical pair. Compare exact standardized radii on all sign vectors.
    a, b = [1, 2, 0, 1, -3], [2, 2, 1, -1, 0]
    _, loss = fourth.witness(a, b, 1, Fraction(1))
    v = sp.Matrix([a, b])
    precision = (v*v.T).inv()
    radii = []
    for signs in product((-1, 1), repeat=len(a)):
        row = v*sp.Matrix(signs)
        radii.append((row.T*precision*row)[0])
    assert sum(radii)/len(radii) == 2
    assert sum(r*r for r in radii)/len(radii) == 8*(1-loss)
