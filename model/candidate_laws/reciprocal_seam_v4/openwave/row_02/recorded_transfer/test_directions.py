"""Compare the charged-sector circuit, the angular integer net and a changed gain."""

from itertools import product

import numpy as np
import pytest

from . import directions as t

r = t.d.ranges


def test_independent_enumeration():
    # Build every word using just three slots, with no pruning or direction recursion.
    q = r.Q
    projectors = [r.pure((x-y)/np.sqrt(2))
                  for x, y in ((r.EYE[0], r.EYE[1]), (r.EYE[1], r.EYE[2]))]
    gates = [r.EYE-(1+1j)*p for p in projectors]
    level = np.array([projectors[0]])
    seen = set()
    for depth in range(t.LEVEL+1):
        normals = r.coordinates(q.T @ level @ q)[:, 1:]
        seen.update(tuple(x) for x in normals.round(10))
        actual = np.array(list(t.settings(depth)))*np.sqrt([3, 3, 1])/4**depth
        assert seen == {tuple(x) for x in actual.round(10)}
        level = np.concatenate([g.conj().T @ level @ g for g in gates])
    assert len(seen) == 259


@pytest.mark.parametrize("field", [0, -1])
def test_one_terminal_detector(field):
    words = t.settings(t.LEVEL)
    effects = t.effects(field, words.values())
    assert abs(effects @ r.S).max() < 1e-12
    np.testing.assert_allclose(effects @ effects, effects, atol=1e-12)
    coords = r.coordinates(r.Q.T @ effects @ r.Q)
    expected = np.array(list(words))*np.sqrt([3, 3, 1])/4**t.LEVEL
    np.testing.assert_allclose(coords[:, 1:], expected, atol=1e-12)
    assert np.isclose(np.linalg.det(coords[:4]), 27/16)
    # Full swaps instead of quarter phases preserve the path and the blank.
    control = t.effects(field, ["".join(w) for w in product("ab", repeat=5)], full=True)
    assert abs(control @ r.S).max() < 1e-12
    assert np.linalg.matrix_rank(r.coordinates(r.Q.T @ control @ r.Q), tol=1e-10) == 3
    x = r.Q @ np.array([1, 1j])/np.sqrt(2)
    diff = r.pure(x)-r.pure(x.conj())
    assert abs(np.trace(control @ diff, axis1=-2, axis2=-1)).max() < 1e-12
    assert abs(np.trace(effects @ diff, axis1=-2, axis2=-1)).max() > .95


def test_angular_cover_and_hidden_reversal():
    reports, tables = t.replay()
    assert sum(table["clicks"].size for table in tables) == 2080
    assert all(x["timing_agrees"] and x["separated"] for x in reports)
    for result in reports:
        assert result["short_minimum"] > .00156
        assert result["longer"] < -.00198
    for rho in t.launches():
        assert abs(np.trace(rho)-1) < 1e-12
        assert np.linalg.eigvalsh(rho).min() > .15
    # A second check of the integer certificate by hull facet distances.
    from scipy.spatial import ConvexHull
    axes = np.array(list(t.settings(10)))*np.sqrt([3, 3, 1])/4**10
    inner = min(-ConvexHull(axes).equations[:, 3])
    assert t.cover() < .963 < inner < .964
