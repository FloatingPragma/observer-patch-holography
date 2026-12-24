"""Audit harmonic extension, flux conservation and the blind phase test."""

from fractions import Fraction

import numpy as np
import pytest
from scipy import sparse
from scipy.sparse.linalg import spsolve

from ...chime import sphere
from ...unison_loom import balance, reader
from .. import clock
from . import depth, measure
from .test_cuts import chart, distance, fan


def solve_stack(d, q, h):
    n = len(d)
    vertical = np.diff(np.eye(h), axis=0)
    lap = sparse.kronsum(
        sparse.csr_matrix(d @ d.T), vertical.T @ vertical, format="csr"
    )
    source = np.zeros(n * h)
    source[:n] = q
    solution = np.r_[spsolve(lap[:-1, :-1], source[:-1]), 0]
    np.testing.assert_allclose(lap @ solution, source, atol=2e-10)
    return solution.reshape(h, n)


def test_unit_vertical_stack():
    _, d = chart(0)
    u, kernel, tail, _ = depth.spectrum(d)
    q = np.zeros(len(d))
    q[[0, 6]] = [1, -1]
    reference = solve_stack(d, q, 1)[0]
    for h in (2, 3, 7, 63, 64, 80):
        volt = solve_stack(d, q, h)
        # Entire projected gradient, not merely the cut sums.
        np.testing.assert_allclose(volt.sum(axis=0) @ d, reference @ d, atol=2e-11)
        index = min(h, depth.LIMIT) - 2
        expected = ((q @ u) * kernel[:, index]) @ u.T
        difference = (reference - volt[0]) @ d - expected @ d
        allowed = (
            (abs(q @ u) * tail) @ abs(u.T @ d)
            if h >= depth.LIMIT
            else np.zeros(d.shape[1])
        )
        assert (abs(difference) <= allowed + 2e-11).all()


@pytest.mark.parametrize("level,h", [(1, 1), (2, 2), (2, 5), (3, 3), (3, 8)])
def test_distribute_across_layers(level, h):
    peers = sphere.adjacency(sphere.sphere(level))
    n = 2**level
    end = 6 * n * n + n * n // 2
    unit = Fraction(1)
    cost = 0
    q = {}

    def transfer(a, b, v):
        nonlocal cost
        i, j = a[0], b[0]
        if i == j:
            assert abs(a[1] - b[1]) == 1
        else:
            assert j in peers[i] and a[1] == b[1]
        assert 0 <= a[1] < h and 0 <= b[1] < h
        q[a] = q.get(a, 0) + v
        q[b] = q.get(b, 0) - v
        cost += v * v

    base = []
    for root, other, sgn in [(0, n * n // 4, 1), (end, end - n * n // 4, -1)]:
        flow, row = fan(peers, root, other, n)
        base.append(row)
        start = root // (n * n) * n * n
        rank = distance(peers, root, range(start, start + n * n))
        for (i, j), v in flow.items():
            size = min(h, rank[i] // 2 + 1)
            for z in range(size):
                transfer((i, z), (j, z), sgn * v / size)
        for i, r in rank.items():
            k = r // 2
            if r % 2 or k == 0 or k >= h:
                continue
            for z in range(k):
                transfer((i, z), (i, z + 1), sgn * Fraction(z + 1, k * (k + 1) ** 2))
    layers = min(h, n)
    for i, j in zip(*base, strict=True):
        for z in range(layers):
            transfer((i, z), (j, z), unit / (n * layers))
    assert {key: v for key, v in q.items() if v} == {(0, 0): 1, (end, 0): -1}
    harmonic = sum(unit / k for k in range(1, n + 1))
    assert cost <= 13 + 4 * harmonic / h


def test_phase_nuisance_and_tail():
    rng = np.random.default_rng(216)
    z = (rng.normal(size=93) + 1j * rng.normal(size=93)) / 8
    groups = np.arange(len(z)) % 5
    phi = rng.uniform(-np.pi, np.pi, len(z))
    offset = rng.uniform(-np.pi, np.pi, 5)[groups]
    bound = rng.random(len(z)) * 0.03
    extra = bound * rng.uniform(-1, 1, len(z))
    mean = 0.5 + np.real(z * np.exp(1j * (phi + offset + extra)))
    row = depth.test_direction(groups, 0.5, z, mean, phi, bound)
    assert row["margin"] <= 0
    assert row["leakage"] < 1e-12
    correct = depth.test_direction(groups, 0.5, z, 0.5 + z.real, phi, bound)
    assert correct["native"] == 0 and correct["margin"] > 0


def test_two_layer_phase_against_actual_link_products(monkeypatch):
    _, ((info, tape, _), _) = next(measure.archives())
    d = balance.design(info)[0]
    contrast = (tape["lo"] - tape["hi"])[: clock.STOP]
    _, phase, _, rows, where, _, _ = depth.design(info, contrast, depth.spectrum(d))
    words = sphere._codes(info).reshape(len(d), -1, 3)[:, : clock.STOP].astype(int)
    ask = (words // 27 != words // 3 % 3).any(axis=2).T.astype(int)
    q = (words[:, :, -1] // 3 % 3).T - words[:, 0, 0] // 27
    # Change every drift before multiplying the actual 5 by 5 matrices.
    # No phase formula and no origin map enter this reconstruction.
    drift = reader.drift
    changes = iter(q)

    def first_layer(momentum):
        row = next(changes)
        missing = solve_stack(d, row, 1)[0] - solve_stack(d, row, 2)[0]
        return drift(momentum - (missing @ d)[:, None, None] * reader.Y)

    monkeypatch.setattr(reader, "drift", first_layer)
    alternate = clock.design(info, contrast, ask)
    alternate = alternate[~alternate["stay"]]
    np.testing.assert_array_equal(alternate["write"] - 1, where[0])
    np.testing.assert_array_equal(alternate["receiver"], where[1])
    for h, (c, z) in zip(depth.HANDS, rows, strict=True):
        direct = abs(clock.amplitude(alternate, *depth.ANGLES[h])) ** 2
        expected = c + np.real(z * np.exp(1j * phase[:, 0]))
        assert max(abs(direct - c - z.real)) > 0.01
        np.testing.assert_allclose(direct, expected, rtol=0, atol=1.0e-8)


def test_close_gradient_uses_preceding_reports():
    _, ((info, tape, _), _) = next(measure.archives())
    d = balance.design(info)[0]
    contrast = (tape["lo"] - tape["hi"])[: clock.STOP]
    pairs, phase, _, _, where, _, _ = depth.design(info, contrast, depth.spectrum(d))
    # Direct solution with one independent potential per layer and home.
    n = len(d)
    words = sphere._codes(info).reshape(n, -1, 3)[:, : clock.STOP].astype(int)
    q = (words[:, :, -1] // 3 % 3).T - words[:, 0, 0] // 27
    delta = np.zeros(n)
    expected = np.zeros(len(pairs))
    for k, row in enumerate(q):
        at = where[0] == k
        expected[at] = delta[pairs[at] // n] - delta[pairs[at] % n]
        delta += (
            reader.H * (5 / 6) * (solve_stack(d, row, 1)[0] - solve_stack(d, row, 2)[0])
        )
    np.testing.assert_allclose(phase[:, 0], expected, atol=1e-10, rtol=0)
