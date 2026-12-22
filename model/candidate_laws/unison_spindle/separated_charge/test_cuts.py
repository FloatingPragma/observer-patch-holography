"""Cross-check weighted cuts against literal home sums and the full graph."""

from collections import deque
from fractions import Fraction

import numpy as np
import pytest
from scipy import sparse
from scipy.sparse.linalg import spsolve

from ...chime import sphere
from .cuts import BANDS, compare, layout, summarize, weights


def chart(level):
    faces = sphere.sphere(level)
    peers = sphere.adjacency(faces)
    pairs = [(i, j) for i, adj in enumerate(peers) for j in adj if i < j]
    d = np.zeros((len(peers), len(pairs)), dtype=np.int8)
    for k, (i, j) in enumerate(pairs):
        d[i, k], d[j, k] = 1, -1
    return peers, d


def literal(peers, d, loads, width):
    result = np.zeros((len(loads), d.shape[1]))
    count = 0
    target = Fraction()
    for a in range(len(loads)):
        for b in range(a + 1, len(loads)):
            gap = b - a
            if gap & (gap - 1):
                continue
            q = loads[b] - loads[a]
            for i in np.flatnonzero(q):
                ball = {i}
                cuts = []
                for distance in range(max(1, 2 * width)):
                    if distance >= width:
                        cuts.append(d[list(ball)].sum(axis=0))
                    if distance + 1 < 2 * width:
                        ball |= {k for j in ball for k in peers[j]}
                if np.count_nonzero(q[list(ball)]) != 1:
                    continue
                count += 1
                for cut in cuts:
                    size = np.count_nonzero(cut)
                    target += Fraction(int(q[i]) ** 2, size)
                    result[b] += q[i] * cut / size
                    result[a] -= q[i] * cut / size
    return count, float(target), result


def test_repeated_endpoints_and_absent_bands():
    peers, d = chart(1)
    loads = np.ones((9, len(peers)), int)
    loads[np.arange(9), [0, 2, 43, 60, 2, 43, 1, 7, 0]] = 0
    loads[[3, 5], 40] = 0
    loads[[3, 5], 5] = 2
    bands = dict(layout(d))
    rng = np.random.default_rng(16)
    field = rng.normal(size=(len(loads), d.shape[1]))
    for width in BANDS:
        n, target, w = weights(loads, bands[width])
        m, expected, other = literal(peers, d, loads, width)
        assert n == m
        assert target == pytest.approx(expected)
        np.testing.assert_allclose(w, other, atol=1e-14)
        np.testing.assert_allclose(w.sum(axis=0), 0, atol=1e-14)
    # Choose any field with the required outward sums. A circulation is invisible.
    exact = field + (loads - 1 - field @ d.T + 1 / len(peers)) @ np.linalg.pinv(d.T)
    rows = compare(loads, exact, exact, bands)
    result = summarize([rows])
    assert result[8] == dict(centers=0)
    for row in result.values():
        if row["centers"]:
            assert row["signal"] == pytest.approx(1.0)
            assert row["control"] == 0
    with pytest.raises(ValueError, match="Unbalanced"):
        weights(loads + np.arange(len(loads))[:, None], bands[0])


def distance(peers, origin, side):
    dist = {origin: 0}
    queue = deque([origin])
    while queue:
        i = queue.popleft()
        for j in peers[i]:
            if j in side and j not in dist:
                dist[j] = dist[i] + 1
                queue.append(j)
    return dist


def fan(peers, root, other, n):
    """Within one original face, reconstruct rows from contact distances."""
    first = (root // (n * n)) * (n * n)
    patch = range(first, first + n * n)
    depth = distance(peers, root, patch)
    order = distance(peers, other, patch)
    rows = [
        sorted((i for i in patch if depth[i] == r), key=order.get)
        for r in range(2 * n - 1)
    ]
    flow = {}
    for k in range(1, n):
        up, down, later = rows[2 * k - 2 : 2 * k + 1]
        assert len(up) == len(down) == k and len(later) == k + 1
        for j, home in enumerate(down):
            flow[up[j], home] = Fraction(1, k)
            flow[home, later[j]] = Fraction(k - j, k * (k + 1))
            flow[home, later[j + 1]] = Fraction(j + 1, k * (k + 1))
    return flow, rows[-1]


@pytest.mark.parametrize("level", range(5))
def test_exact_fans_and_minimum(level):
    peers = sphere.adjacency(sphere.sphere(level))
    n = 2**level
    offset = n * n // 4
    # Faces (0, 11, 5) and (5, 11, 4) share the base. Both start
    # counting along it from vertex 11, in their own local order.
    end = 6 * n * n + 2 * offset
    left, a = fan(peers, 0, offset, n)
    right, b = fan(peers, end, end - offset, n)
    f = dict(left)
    f.update({(j, i): x for (i, j), x in right.items()})
    f.update({(i, j): Fraction(1, n) for i, j in zip(a, b, strict=True)})
    # Check every transfer and divergence with exact rational arithmetic.
    q = [Fraction() for _ in peers]
    for (i, j), x in f.items():
        assert j in peers[i] and (j, i) not in f
        q[i] += x
        q[j] -= x
    assert q[0] == 1 and q[end] == -1 and sum(map(abs, q)) == 2
    h = sum(Fraction(1, i) for i in range(1, n + 1))
    norm = sum(x * x for x in f.values())
    assert norm == Fraction(10, 3) * h - Fraction(5, 3 * n) - Fraction(2, 3)
    # One potential fixed to zero, independent of both fans.
    adj = sparse.csr_matrix(
        (np.ones(3 * len(peers)), np.ravel(peers), np.arange(0, 3 * len(peers) + 1, 3)),
        shape=(len(peers),) * 2,
    )
    lap = 3 * sparse.eye(len(peers), format="csr") - adj
    q = np.array(q, float)
    potential = np.r_[spsolve(lap[:-1, :-1], q[:-1]), 0]
    np.testing.assert_allclose(lap @ potential, q, atol=1e-10)
    # The first five original faces meet at vertex zero. In each
    # sector the row k ends at dual depth 2(k-1).
    layers = {}
    for top in range(0, 5 * n * n, n * n):
        layers.update(distance(peers, top, range(top, top + n * n)))
    seen = set()
    for k in range(1, n + 1):
        inside = {i for i, depth in layers.items() if depth <= 2 * (k - 1)}
        cut = {(i, j) for i in inside for j in peers[i] if j not in inside}
        assert len(inside) == 5 * k * k and len(cut) == 5 * k
        assert 0 in inside and end not in inside and not seen.intersection(cut)
        seen.update(cut)
    assert float(h / 5) <= q @ potential <= float(norm)
