"""An interval constraint first, then the short preparations and all copies."""

from fractions import Fraction
import json
from pathlib import Path

import numpy as np
import pytest
import sympy as sp

from ...janus_carry.trial import neighbours
from . import law, prepare, reader, twice


def test_best_short_preparation():
    z = sp.Symbol("z")
    square = sp.Poly(4*(1-z)*((19+32*z**2)/36)**2, z)
    upper = Fraction(1073, 1000)**2
    for target in (1, upper):
        assert (square-target).count_roots(0, sp.Rational(3, 4)) == 0
    assert 1 < square.eval(0) < upper
    assert square.eval(Fraction(3, 5)) > Fraction(1072, 1000)**2
    # Compare every possible denominator and integer pair of squared lengths.
    # At zero the lower endpoint cannot be met exactly (negative slope).
    candidates = []
    for d in range(1, 7):
        for a in range(d*d//2+1, d*d):
            for b in range(2*d*d):
                if all(1 <= 4*(1-t)*(a+b*t*t)**2/d**4 < upper
                       for t in (Fraction(0), Fraction(1, 5), Fraction(1, 2), Fraction(3, 4))):
                    candidates.append((d, a, b))
    assert candidates == [(6, 19, 31), (6, 19, 32), (6, 19, 33)]
    assert 31 % 8 not in {(i*i+j*j+k*k) % 8 for i in range(8) for j in range(8) for k in range(8)}
    # The earlier two hats alone do not decide the new K=4 case.
    assert square.eval(Fraction(15, 17)**2) > 1
    assert square.eval(Fraction(203, 213)**2) < 1
    assert square.diff().count_roots(Fraction(203, 213)**2, 1) == 0


def test_refined_ratio():
    # Assign 2,1,-1,-2 on successive distance layers from one old vertex.
    _, adj, _ = reader.surface(neighbours(0))
    heights = {0: 2}
    for level in (1, -1, -2):
        reached = {j for i in heights for j in adj[i] if j not in heights}
        heights.update({i: level for i in reached})
    assert sum(heights.values()) == 0 and len(heights) == len(adj)
    triangles = [(heights[i], heights[j], heights[k]) for i, row in enumerate(adj)
                 for j in row for k in row if i < j < k and j in adj[k]]
    assert len(triangles) == 20
    for size in (1, 2, 4, 8):
        mass = energy = total = 0
        for a, b, c in triangles:
            # Use integers throughout. All heights have been multiplied by size.
            for i in range(size):
                for j in range(size-i):
                    u = a*(size-i-j)+b*i+c*j
                    triples = [(u, u+b-a, u+c-a)]
                    if i+j+2 <= size:
                        triples.append((u+b+c-2*a, u+b-a, u+c-a))
                    for x, y, z in triples:
                        total += x+y+z
                        mass += x*x+y*y+z*z
                        energy += (x-y)**2+(y-z)**2+(z-x)**2
        assert total == 0
        assert energy == 100*size**2
        assert mass == size**2*(65*size**2+25)


def test_encoding():
    for power in (0, 1):
        m = 45**power
        for x in range(-m, m+1):
            for y in range(-m, m+1):
                v = twice.code(x, y, m)
                assert abs(v) <= twice.width(power)
                assert twice.split(v, m) == (x, y)
    with pytest.raises(ValueError, match="incoming mean"):
        list(reader.measure([], 6, [], passes=2))
    with pytest.raises(ValueError, match="initial exchanges"):
        law.settle(0, 16700000, passes=3)


@pytest.mark.parametrize("level", [0, 1])
def test_formula(level):
    _, faces, _ = reader.surface(neighbours(level))
    adj = np.array([[j in row for j in range(len(faces))] for row in faces])
    sizes = adj.sum(axis=1)
    i, j = np.nonzero(adj)
    dest = np.eye(len(faces), dtype=np.int64)[:, i]
    orig = np.eye(len(faces), dtype=np.int64)[:, j]
    reverse = (i == j[:, None]) & (j == i[:, None])
    step = (orig.T*(30//sizes)) @ dest - 15*reverse
    # Compare both local directions with two averages on whole rings.
    a = step+step.T
    assert np.array_equal(a @ a, step @ step + step.T @ step.T + 450*np.eye(len(i)))
    assert np.array_equal(dest @ a, (adj*(30//sizes)) @ dest)
    assert np.array_equal(orig @ a, (adj*(30//sizes)) @ orig)
    base = np.array([3, 3, 1])
    contrast = np.array([4, -4, 0])
    assert (base @ base, contrast @ contrast, base @ contrast) == (19, 32, 0)
    beta = np.linalg.eigvalsh(adj/np.sqrt(sizes[:, None]*sizes))[:-1]
    g = (19+32*beta**4)/36
    r = 2*np.sqrt(1-beta**2)*g
    shape = (max(r)-min(r))/(max(r)+min(r))
    assert min(r) > 1
    assert (max(r), shape) == pytest.approx([(1.037016, .014327), (1.059358, .024981)][level],
                                            abs=1e-6)
    if level:
        h = np.stack((g, beta**2*g))
        np.testing.assert_allclose(h.sum(axis=1), [23.617490, 4.375368], atol=1e-6)
        np.testing.assert_allclose(np.sqrt(2*(h**2).sum(axis=1)/98), [.536011, .177938], atol=1e-6)


@pytest.mark.parametrize("level", [0, 1])
def test_receipts(level):
    saved = json.loads(Path(__file__).with_name("twice.json").read_text(encoding="utf-8"))
    data = prepare.collect(level, spread=True)
    assert data == saved[level]
    if not level:
        assert data["free"] == {"censored": 4}
        assert not data["mean_power"]
        return
    assert sum(data[k]["places"] for k in ("free", "8", "10")) == 98*80*3*3
    assert data["8"]["silent_excluded"] > 0
    assert data["10"]["silent_different"] == data["10"]["reversed_different"] == 0
    assert data["10"]["affected"] > 0
