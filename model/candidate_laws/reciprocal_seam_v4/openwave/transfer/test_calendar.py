"""Dense native propagators versus the charged alternating path reduction."""

from itertools import permutations
import json
from pathlib import Path

import numpy as np
import pytest
from scipy.linalg import expm

from . import calendar as c
from ...runner import check


def test_replay_and_receiver_controls():
    record = c.read()
    check(record, json.loads(Path(c.__file__).with_suffix(".json").read_bytes()))
    stop = record["six"]["stops"][0]
    assert stop["counts"] == 3 and abs(stop["native"][0] - 0.571791741398) < 1e-12
    for label in ("no_phase", "no_prefix", "two_counts"):
        assert abs(stop[label][0] - stop["native"][0]) > 0.005
    ten = record["ten"]
    assert ten["prefix_visits"] == 13 and ten["phase_links"] == 11
    assert max(ten["stops"][0]["fragment_probability"]) < 1e-26
    assert min(ten["stops"][-1]["fragment_probability"]) > 8e-5


def matrices(labels, order):
    # Nonuniform static offsets, alternating edge orientations, all input columns.
    edges = [(i + 1, i) if i % 2 else (i, i + 1) for i in order]
    sector = c.Sector(edges, dict(enumerate(labels)), [i - 2 for i in order])
    bonds = [order.index(i) for i in range(len(edges))]
    cal = c.from_sector(sector, bonds)
    n = len(sector.words)
    ident = np.eye(n, dtype=complex)
    w = cal.transform(ident[:, None, :])
    np.testing.assert_allclose(
        cal.transform(w, inverse=True)[:, 0], ident, rtol=0, atol=2e-13
    )
    w = w[:, 0]
    u = ident
    for matching in sector.layers:
        u = expm(-1j * sector._generator(matching)) @ u
    v = cal.sweep(ident[:, None, :])[:, 0]
    np.testing.assert_allclose(w @ u, v @ w, atol=2e-13, rtol=0)
    # Independent ordinary contact matrices, with the entire electric term
    # at each parity layer. The single-link case has no second visit.
    if len(order) == 1:
        np.testing.assert_allclose(v, u, rtol=0, atol=2e-13)
    else:
        delta = (len(sector.layers) - 2) / 4
        e = np.diag(np.exp(-1j * delta * sector.electric))
        even, odd = [expm(-1j * sector._generator(bonds[j::2])) for j in (0, 1)]
        np.testing.assert_allclose(v, e @ odd @ e @ e @ even @ e, atol=2e-13, rtol=0)
    idx = sorted(range(n), key=sector.words.__getitem__)
    return u[np.ix_(idx, idx)], v[np.ix_(idx, idx)]


def test_every_order_through_six_holders():
    for n in range(2, 7):
        for order in permutations(range(n - 1)):
            matrices([5] + [1] * (n - 1), order)


def test_equal_duration_distinct_colours_and_boundaries():
    labels = [5, 1, 2, 3, 4]
    u, v = matrices(labels, [0, 1, 3, 2])
    r, s = matrices(labels, [3, 2, 0, 1])
    np.testing.assert_allclose(v, s, atol=2e-13, rtol=0)
    assert np.max(abs(abs(u) ** 2 - abs(r) ** 2)) > 0.05
    # Duration is essential even for the spectrum in this charged sector.
    _, t = matrices(labels, [0, 2, 1, 3])
    assert abs(abs(v.trace()) - abs(t.trace())) > 0.01


def test_forbidden_schedules():
    for layers in ([[0, 1]], [[0], [1], [1]], [[1]], []):
        with pytest.raises(ValueError):
            c.schedule(layers, 2)


def test_gap_looks_one_sweep_ahead():
    raw = json.loads(Path(c.escape.__file__).with_suffix(".json").read_bytes())
    layers = raw["layers"]
    prefix = c.schedule(layers, 11)[2]
    ordered = [k for layer in layers for k in layer]
    assert ordered[-2:] == [2, 5]
    corrected = ordered[:-2] + [5, 8, 7, 9]
    # Every pair of neighbouring links has exactly the same sequence.
    for i in range(10):
        assert [j for j in corrected if j in (i, i + 1)] == [
            k for group in prefix for k in group if k in (i, i + 1)
        ]
    assert all({k, k + 1}.isdisjoint({5, 6}) for k in (2, 8, 7, 9))
    # Check the bare detector immediately after a coherent count-20 flag
    # and after a further sweep against two native sweeps, with no gap test
    # between them. QR spans the whole conditional preparation family.
    data, spaces, ids = c.escape.m.sector(12)
    v, price, gap, floor = c.escape.setup(data, spaces, ids)
    turns, det = c.escape.projection()
    cal = c.signed_calendar(data, layers)
    row = next(q for q in raw["release"] if q["count"] == 20)
    y = np.linalg.qr(c.escape.decode(row["fragment_block"]))[0]
    v[:] = 0
    v[floor] = det[None, :, None] * y[:, None, :]
    z = cal.transform(v)
    rotations = [(np.eye(5) + s - 1j * (np.eye(5) - s)) / 2 for s in turns]
    gates = [c.escape.m.gate(k, data, rotations) for k in range(11)]
    phase = np.exp(-1j * price / 108)[:, None, None]

    def reading(a):
        q = a[gap].reshape(-1, 6)
        return q.conj().T @ q

    for i, expected in enumerate(([0.25000477, 0.25006427], [0.03098215, 0.05899760])):
        if i:
            z = cal.sweep(z)
        for layer in layers:
            v *= phase
            for k in layer:
                gates[k](v)
        np.testing.assert_allclose(reading(z), reading(v), atol=2e-13, rtol=0)
        np.testing.assert_allclose(
            np.linalg.eigvalsh(reading(v))[[0, -1]], expected, atol=5e-9, rtol=0
        )
