"""Independent checks for the bridge inequality, weighted signs and surviving rival."""

import json
from math import pi
from pathlib import Path

import numpy as np
from scipy.linalg import expm

from ...dynamics import Sector, RATE
from . import choice as m


def test_original():
    a = m.read()
    m.check(a, json.loads(Path(m.__file__).with_name("choice.json").read_bytes()))
    np.testing.assert_allclose(a["weights"], 1, atol=1e-13, rtol=0)
    for name, k in (("equal", "equal_price"), ("biased", "biased")):
        r = a["bridge"][k]
        np.testing.assert_allclose(
            a["bridge_controls"]["registered"][name],
            [r["first"], r["second"]],
            atol=1e-13,
            rtol=0,
        )
        assert r["coherence_floor"] > 0.4977 and r["monitored_ceiling"] < 0.751
    for k, t in a["bridge_controls"].items():
        assert t["equal"][1] != t["biased"][1]
        if k != "registered":
            assert t["equal"][1] < 0.51
    assert max(map(abs, a["held_residuals"].values())) < 1e-12


def test_bridge_bound():
    rng = np.random.default_rng(2026120113)
    for d in (1, 2, 4):
        for _ in range(100):
            a = rng.normal(size=(2 * d, 2)) + 1j * rng.normal(size=(2 * d, 2))
            ks = np.linalg.qr(a)[0].reshape(d, 2, 2)

            def step(r):
                return sum(k @ r @ k.conj().T for k in ks)

            rho = step(np.diag([1, 0]))
            p, r = rho[1, 1].real, step(rho)[1, 1].real
            assert abs(rho[0, 1]) + 1e-12 >= m.bridge_bound(p, r)


def test_weighted_conservation():
    for a, b, c in [(1, 1, 1), (1, 2, -3), (5, 2, 0.4)]:
        value = a * (m.ONE - m.A) + b * (m.ONE - m.B) + c * m.C
        u = expm(1j * np.arctan(c / a) * m.B) @ expm(1j * np.arctan(c / b) * m.A)
        np.testing.assert_allclose(u.conj().T @ value @ u, value, rtol=0, atol=2e-13)
        for v in m.STARTS.values():
            r0, r = m.row(*m.decode([a, b, c]), v)
            assert abs((r - r0)[2:5] @ [a, b, c]) < 1e-12
            expected = u @ v / np.linalg.norm(v)
            np.testing.assert_allclose(
                r[:2], abs(expected[:2]) ** 2, atol=1e-13, rtol=0
            )
    # The three probes span traceless operators on the standard plane.
    tracefree = (m.A - m.B, m.A + m.B - 2 * m.A @ m.B @ m.A, m.C)
    responses = [
        [np.vdot(v, h @ v).real for h in tracefree] for v in (m.X, m.Z, m.X + 1j * m.Y)
    ]
    assert abs(np.linalg.det(responses)) > 1


def test_phase_witness():
    rng = np.random.default_rng(2026120113)
    for _ in range(50):
        a, b = rng.random(2) * np.exp(2j * pi * rng.random(2))
        v = m.selected(a, b)
        assert abs(v["ordered"] - b.imag / 2) < 1e-13
        assert abs(v["remote"] - (1 - a.imag) / 2) < 1e-13


def test_whole_colour_rival():
    def layers(s):
        full = []
        for i, active in enumerate(s.layers):
            (k,) = active
            active_colours = [
                j
                for j, w in enumerate(s.words)
                if all(1 <= w[s.owners.index(t)] <= 3 for t in s.edges[k])
            ]
            change = s._generator(active)
            project = np.diag(np.isin(np.arange(len(s.words)), active_colours))
            extra = (
                (pi / 2 - RATE)
                * project
                @ (np.eye(len(s.words)) - np.eye(len(s.words))[s.swaps[k]])
            )
            assert np.allclose(extra, extra.T)
            full.append((expm(-1j * change), expm(-1j * (change + extra))))
        return full

    edges = [(16, 12), (0, 16)]
    # All amplitudes, including both strict orientations, agree in these sectors.
    for sector in (
        Sector([(0, 16)], {0: 5, 16: 1}, [-2]),
        Sector([(0, 16)], {0: 5, 16: 1}, [-1]),
        Sector(edges, {0: 5, 16: 1, 12: 1}, [-1, -2]),
        Sector(edges, {0: 0, 16: 4, 12: 5}, [3, 3]),
        *(Sector([(0, 16)], {0: tag, 16: 0}, [0]) for tag in range(1, 6)),
    ):
        for old, new in layers(sector):
            np.testing.assert_allclose(old, new, atol=1e-13, rtol=0)
    for tag in (2, 3):
        s = Sector(edges, {0: tag, 16: 1, 12: 1}, [-1, -2])
        (a, a2), (b, b2) = layers(s)
        x = s.launch()
        np.testing.assert_allclose(a @ x, a2 @ x, atol=1e-13, rtol=0)
        assert abs(np.vdot(x, b @ a @ x)) ** 2 > 0.49
        assert abs(np.vdot(x, b2 @ a2 @ x)) < 1e-13


def test_general_invariant():
    # Full Hermitian operator basis, without assuming a sign ansatz.
    units = np.eye(9).reshape(9, 3, 3)
    basis = [units[4 * j] for j in range(3)]
    for i, j in [(0, 1), (0, 2), (1, 2)]:
        h = units[3 * i + j]
        basis.extend([h + h.T, 1j * (h - h.T)])

    def kernel(a, b):
        cols = []
        for h in basis:
            dh = m.contact(m.contact(h, m.B, np.conj(b)), m.A, np.conj(a)) - h
            cols.append(np.r_[dh.real.ravel(), dh.imag.ravel()])
        _, s, vh = np.linalg.svd(np.array(cols).T)
        return np.einsum("ij,jkl->ikl", vh[s < 1e-11], np.array(basis))

    for a, b, n in [
        (1, 1, 9),
        (0, 1, 5),
        (-1, -1, 3),
        (-1, -1j, 3),
        (0.5j, -1j, 2),
        (-1j, 0, 2),
        (-1j, -1j, 3),
    ]:
        fixed = kernel(a, b)
        assert len(fixed) == n
        if a != 1 and b != 1:
            uniform = np.ones((3, 3)) / 3
            np.testing.assert_allclose(
                uniform @ fixed, fixed @ uniform, atol=1e-12, rtol=0
            )
        d = fixed.diagonal(axis1=1, axis2=2).real
        if (a, b) == (-1j, -1j):
            assert np.max(abs(d[:, 1] - d[:, 0])) > 0.1
            np.testing.assert_allclose(d[:, 0], d[:, 2], atol=1e-12, rtol=0)
        elif a != 1 or b != 1:
            assert min(np.linalg.norm(d[:, 1] - d[:, j]) for j in (0, 2)) < 1e-12


def test_directional_copy():
    assert abs(m.marked("none") - 0.125) < 1e-13
    assert abs(m.marked("A") - 0.375) < 1e-13
    assert abs(m.marked("B") - 0.125) < 1e-13
    assert abs(m.marked("AB") - 0.375) < 1e-13


def test_two_sharp_drifts_and_summed_control():
    def drift(a, label):
        before, after = m.row(a, -1j, m.STARTS[label])
        return (after - before)[2:5]

    for a in (1, -1, 0, -1j, 0.4 + 0.3j, (1 - 1j) / 2):
        np.testing.assert_allclose(
            drift(a, "z")[:2],
            [-(1 - a.real) / 4 + a.imag / 2, (1 - a.real) / 2],
            rtol=0,
            atol=1e-14,
        )
    mix = (1 - 1j) / 2
    np.testing.assert_allclose(drift(mix, "x"), drift(-1j, "x"), rtol=0, atol=1e-14)
    np.testing.assert_allclose(drift(mix, "z"), drift(-1j, "z") / 2, rtol=0, atol=1e-14)
    assert abs(sum(drift(mix, "x+iy")) - 0.5) < 1e-14
