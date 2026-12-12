"""Independent position readout, rate controls and curvature checks."""

from itertools import combinations, product

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import eigsh, expm_multiply

from model.candidate_laws.reciprocal_seam.openwave.row_26.inertial_transfer import (
    compare as c,
)


def test_full_position_readout():
    """Finite differences on all 1225 pairs. No translation or band reduction."""
    size = 5
    k = 8 * np.pi / size
    t = 1.25
    words = list(combinations(product(range(2), range(size), range(size)), 2))
    index = {s: i for i, s in enumerate(words)}

    def x(v):
        s, i, j = v
        return i + (j + s) / 2

    def pointer(r):
        return np.sin(k * r) / k

    f = np.array([np.mean([pointer(x(v)) for v in s]) for s in words])
    data = []
    for word, i in index.items():
        for v in word:
            s, a, b = v
            for di, dj in ((0, 0), (1, 0), (0, 1)):
                d = 2 * s - 1
                w = (1 - s, (a + d * di) % size, (b + d * dj) % size)
                if w in word:
                    continue
                j = index[tuple(sorted((set(word) - {v}) | {w}))]
                ramp = pointer((x(v) + x(w)) / 2)
                data.extend([(i, i, 8.5, ramp), (i, j, -0.5, ramp)])
    r, col, value, ramp = np.array(data).T

    def operator(gain):
        return coo_matrix(
            (value * (1 + gain * ramp), (r.astype(int), col.astype(int)))
        ).tocsr()

    h = operator(0)
    levels, modes = eigsh(h, k=1, which="SA", v0=np.ones(len(words)), tol=1e-13)

    def rate(gain):
        dt = 0.00001
        launch = expm_multiply(-1j * t * operator(gain), modes[:, 0])

        def record(ds):
            return f @ np.abs(expm_multiply(-1j * ds * h, launch)) ** 2

        return (record(dt) - record(-dt)) / (2 * dt)

    eps = 0.0003
    pos, neg = rate(eps), rate(-eps)
    assert neg > 0 > pos
    assert abs(pos + neg) < 1e-9
    assert abs(rate(0)) < 1e-9
    control = c.readings()["uncut_5x5"]
    assert abs((pos - neg) / (eps * t) - control["slope"]) < 1e-7
    assert abs(levels[0] - control["work"]) < 1e-8


def test_recoil_and_response():
    for depth in (None, 2, 4, 8):
        graph = c.chart(depth)
        energy, curvature, psi = c.recoil(graph)
        k0 = 0.003
        delta = np.linalg.eigvalsh(c.blocks(graph, k0)[0])[0] - energy
        np.testing.assert_allclose(2 * delta / k0**2, curvature, rtol=1e-5)
        if depth is not None:
            assert 34 - 1 / 7 <= energy < 34
            assert 1 / 210 < curvature < 1 / 76
            assert np.linalg.norm(psi[:3]) ** 2 > 98 / 99
        else:
            assert abs(curvature - 0.25) < 1e-13
        args = (graph, 4 * np.pi / 384, 192, psi, energy)
        odd = c.readout(*args, contrast=0.0)
        load = c.readout(*args, odd=0.0)
        np.testing.assert_allclose(odd + load, c.readout(*args), atol=1e-11)
        if depth is None:
            assert abs(odd) < 1e-12
        else:
            assert -0.014 < odd < -0.012
        for offset in (0.0, -12.0, 24.0):
            measured = c.readout(graph, 4 * np.pi / 384, 192, psi, energy, offset)
            target = -(energy + graph[0].shape[1] * offset) * curvature
            np.testing.assert_allclose(measured, target, rtol=0.003)


def test_translation_cycle():
    a, b = c.A, (1, 0, 0)
    u, v = (0, 1, 0), (1, 1, 0)
    word = {a, b}
    cycle = []
    for x, y in ((b, u), (a, b), (u, v), (b, u)):
        cycle.append(c.home(word))
        assert x in word and y in c.around(x) and y not in word
        word = (word - {x}) | {y}
    assert len(set(cycle)) == 4
    assert word == {u, v}
    assert c.home(word) == cycle[0]
    assert c.coordinate(u) - c.coordinate(a) == c.coordinate(v) - c.coordinate(b) == 1


def test_record():
    assert c.matches(c.OUT, c.readings())
