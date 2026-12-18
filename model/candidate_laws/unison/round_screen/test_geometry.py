"""Check the proposed chart on the triangulations received by Unison home 0."""

import numpy as np
import pytest
from scipy.sparse import coo_matrix, diags
from scipy.sparse.linalg import eigsh

from model.candidate_laws.chime import memory
from model.candidate_laws.unison import observer
from model.candidate_laws.unison.round_screen.geometry import chart


def _from_xyz(g, t, slots):
    """Independent triangle assembly using Euclidean cross and dot products."""
    tri = g.radius * g.xyz[t]
    x = tri - np.roll(tri, 1, axis=1)
    y = np.roll(tri, -1, axis=1) - np.roll(tri, 1, axis=1)
    twice_area = np.linalg.norm(np.cross(x, y), axis=2)
    cot = (x * y).sum(axis=2) / twice_area
    weight = np.bincount(slots.ravel(), weights=cot.ravel()) * np.sqrt(3) / 2
    area = np.bincount(t.ravel(), weights=twice_area.ravel()) / (3 * np.sqrt(3))
    return area, weight


@pytest.mark.parametrize(
    "level, expected_kmax",
    [(0, 11.39661212), (1, 10.55366478), (2, 11.79965111), (3, 13.73335927)],
)
def test_received_triangles_and_step(level, expected_kmax):
    log = observer.receive(level, who=0)[0]
    edges, _, slots, _ = memory.chart(log)
    t = np.asarray(log["faces"])
    g = chart(t)
    np.testing.assert_array_equal(g.edges, edges)
    assert np.all(g.area > 0) and np.all(g.weight > 0)
    np.testing.assert_allclose(4 * np.pi * g.radius**2, len(t) * np.sqrt(3) / 4)
    np.testing.assert_allclose(np.linalg.norm(g.xyz, axis=1), 1, atol=1e-14)
    np.testing.assert_array_equal(g.opposite[g.opposite], np.arange(len(g.area)))
    np.testing.assert_allclose(g.xyz[g.opposite], -g.xyz, atol=1e-14)
    np.testing.assert_allclose(g.area[g.opposite], g.area, atol=1e-13)
    area, weight = _from_xyz(g, t, slots)
    np.testing.assert_allclose(g.area, area, rtol=1e-12)
    np.testing.assert_allclose(g.weight, weight, rtol=1e-12)
    if level == 0:
        np.testing.assert_allclose(g.weight, 1, rtol=1e-13)

    # The homogeneous kick-drift-kick step needs h² λmax < 4 for the
    # oscillatory modes. The row-sum bound on M^-1 L also covers multiplicity.
    a, b = g.edges.T
    w = coo_matrix((g.weight, (a, b)), shape=(len(area),) * 2).tocsr()
    w += w.T
    degree = np.asarray(w.sum(axis=1)).ravel()
    inv = diags(g.area**-0.5)
    K = inv @ (diags(degree) - w) @ inv
    np.testing.assert_allclose(K @ np.sqrt(g.area), 0, atol=2e-14)
    kmax = eigsh(
        K,
        k=1,
        which="LA",
        return_eigenvectors=False,
        v0=np.random.default_rng(142).normal(size=len(area)),
    )[0]
    assert kmax == pytest.approx(expected_kmax, abs=1e-7)
    bound = 2 * np.max(degree / g.area)
    assert kmax <= bound and (1 / 3) ** 2 * bound < 4


def test_chart_ignores_labels_frame_and_triangle_order():
    t = np.asarray(observer.receive(2, who=0)[0]["faces"])
    first = chart(t)
    rng = np.random.default_rng(173)
    ids = rng.permutation(len(first.area))
    shuffled = rng.permutation(ids[t])
    shuffled[::2] = shuffled[::2, ::-1]
    other = chart(shuffled.tolist())
    np.testing.assert_allclose(other.area[ids], first.area, rtol=1e-12)
    np.testing.assert_array_equal(other.opposite[ids], ids[first.opposite])
    np.testing.assert_allclose(
        other.xyz[ids] @ other.xyz[ids].T, first.xyz @ first.xyz.T, atol=1e-13
    )
    lookup = {tuple(edge): w for edge, w in zip(other.edges, other.weight)}
    mapped = [lookup[tuple(sorted(pair))] for pair in ids[first.edges]]
    np.testing.assert_allclose(mapped, first.weight, rtol=1e-12)


def test_missing_or_duplicated_face_is_rejected():
    t = np.asarray(observer.receive(1, who=0)[0]["faces"])
    with pytest.raises(ValueError):
        chart(t[:-1])
    t[0] = t[1]
    with pytest.raises(ValueError):
        chart(t)
