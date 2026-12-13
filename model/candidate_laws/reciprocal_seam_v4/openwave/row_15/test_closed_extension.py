"""An extra local turn leaves all integer counts and the four-point loop fixed."""

import numpy as np
from scipy.linalg import expm
from scipy.sparse import diags

from ..row_13 import steady_pair as p


def high(g, k):
    s, ix = g.gates[k]
    d = np.repeat((g.d[:, k] - g.d[ix, k]) / 2, 5)
    a = (g.eye + diags(1 / np.hypot(d, p.G)) @ (diags(d) - p.G * s)) / 2
    assert np.linalg.norm((a @ a - a).data) < 1e-11
    assert np.linalg.norm((a.T - a).data) < 1e-11
    return a


def test_integer_and_interpolated_cycles():
    g = p.Guide()
    _, v = p.source()
    products = {m: np.ones((2, 2), complex) for m in (1, 2, 256)}
    x = v
    prices = np.zeros((2, 2))
    for links in p.LAYERS:
        h = g.generator(links)
        turns = [high(g, k) for k in links]
        for i, a in enumerate(turns):
            for b in [h, *turns[:i]]:
                assert np.linalg.norm((a @ b - b @ a).data) < 1e-11
        for j in range(2):
            h_j = h + j * 2 * np.pi * sum(turns)
            prices[j] += np.diag(x.conj().T @ (h_j @ x)).real
            for m in products:
                y = g.layer(links, 1 / m) @ x
                if j:
                    for a in turns:
                        y += np.expm1(-2j * np.pi / m) * (a @ y)
                # Equal overlaps along each constant-generator segment.
                products[m][j] *= np.diag(x.conj().T @ y) ** m
        x = g.layer(links) @ x
    z = np.diag(v.conj().T @ x)
    assert np.linalg.norm(x - v * z) < 1e-10
    q = -np.angle(z)
    for m, expected in [
        (1, [0.02195357] * 2),
        (2, [0.19517797, 0.61206614]),
        (256, [0.29538323, 0.39215384]),
    ]:
        # The final copy is the original ray with its original phase.
        cycle = products[m] * np.exp(1j * q)
        phase = np.angle(cycle[:, 0] * cycle[:, 1].conj())
        assert np.max(abs(phase - expected)) < 1e-7
        if m == 1:
            assert np.linalg.norm(cycle[0] - cycle[1]) < 1e-10
        if m == 2:
            assert min(abs(cycle[0])) > 0.39 and max(abs(cycle[1])) < 0.011
    assert (
        np.max(abs((q - prices) @ np.array([1, -1]) - [0.29538963, 0.39267368])) < 1e-7
    )


def test_half_visit_charge_control():
    # Sharp LU or UL with zero incoming field. Thirds -3 and 0.
    h = np.diag([9 / 108, 0]) + p.G * np.array([[1, -1], [-1, 1]])
    w = np.hypot(p.G, 1 / 24)
    hi = (np.eye(2) + (h - np.trace(h) * np.eye(2) / 2) / w) / 2
    other = h + 2 * np.pi * hi
    assert np.linalg.norm(expm(-1j * other) - expm(-1j * h)) < 1e-12
    rates = np.array([abs(expm(-0.5j * a)[0, 1]) ** 2 for a in (h, other)])
    expect = (p.G / w) ** 2 * np.array([np.sin(w / 2), np.cos(w / 2)]) ** 2
    assert np.max(abs(rates - expect)) < 1e-12
    assert np.max(abs(rates - [0.14642520, 0.85076822])) < 1e-7
