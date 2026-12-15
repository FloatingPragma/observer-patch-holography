"""Audit the frame lottery on every GH operator and a direct pair transmission."""

from fractions import Fraction as F
from math import pi

import numpy as np

from ... import charts
from . import colour_ruler as c

I9 = np.eye(9)
EVEN = I9 - c.ODD
OMEGA = np.outer(c.ONE, c.ONE) / 3
REAL_SECTORS = (OMEGA, c.ODD, EVEN - OMEGA)


def frames():
    rotations = {p: u[:3, :3] for p, _, u in charts.lifts()}
    assert len(rotations) == 60
    axes = [j for j, k in enumerate(charts._opposites()) if j < k]
    assert len(axes) == 6
    kicks = [np.linalg.matrix_power(charts.pulse(j, pi / 6)[:3, :3], 6) for j in axes]
    return list(rotations.values()), kicks


def average(bank):
    # Operator coordinates (a,b),(i,j) on both sites, using row-major vec.
    rows = np.array([np.kron(r, r).ravel() for r in bank])
    t = rows.T @ rows.conj() / len(bank)
    return t.reshape(9, 9, 9, 9).transpose(0, 2, 1, 3).reshape(81, 81)


def projection(sectors):
    return sum(np.outer(p, p.conj()) / np.trace(p) for p in sectors)


def test_frame_action_on_all_81_inputs():
    rotations, kicks = frames()
    real = average(rotations)
    np.testing.assert_allclose(real, projection(REAL_SECTORS), atol=2e-14, rtol=0)
    for h in kicks:
        assert abs(abs(np.trace(h.T @ h)) - 1) < 1e-14
    assert F(1, 16) + F(15, 16) * F(1, 9) == F(1, 6)
    full = (np.eye(81) + 15 * average(kicks)) @ real / 16
    np.testing.assert_allclose(full, projection((EVEN, c.ODD)), atol=2e-14, rtol=0)


def test_pooled_rays_before_division():
    index = c.ports()
    expected = ((-1 / 12, 7 / 24), (1 / 2, 0), (1 / 6, 1 / 6))
    for proj, pair in zip(REAL_SECTORS, expected, strict=True):
        paths = c.survey(proj / np.trace(proj), index)["paths"]
        for link, gain in zip(("DH", "DI"), pair, strict=True):
            assert abs(paths[link]["unturned_sign"] - gain) < 1e-14
    blind = 2 * OMEGA / 3 + (EVEN - OMEGA) / 15
    assert c.survey(blind, index)["paths"]["DH"]["squared_distance"] is None
    r = c.survey(c.invariant(0), index)
    assert abs(r["paths"]["DH"]["unturned_sign"] - 1 / 8) < 1e-14
    for link, path in r["paths"].items():
        expected = 1 if "G" in link else 2 + 2 / np.sqrt(5)
        assert abs(path["squared_distance"] - expected) < 1e-13
    assert c.survey(c.invariant(1), index)["paths"]["DI"]["squared_distance"] is None


def test_complex_receiver_undo_and_fixed_preparation():
    rotations, kicks = frames()
    u = (kicks[0] @ rotations[7]).conj().T
    ray = np.arange(9) + 1j * np.arange(9)[::-1] ** 2
    gh = np.outer(ray, ray.conj()) / np.vdot(ray, ray)
    uu = np.kron(u, u)
    effective = uu.conj().T @ gh @ uu
    turns = c.turns(c.ports(), pi / 2)
    launch = u @ turns["D"] @ c.COLOUR @ turns["D"].conj().T @ u.conj().T
    rec = turns["H"] @ c.COLOUR @ turns["H"].conj().T

    # Direct D-G then G-H propagation on D,G,H, with no I needed yet.
    gate = (I9 + 1j * c.SWAP) / np.sqrt(2)
    w = np.kron(c.ONE, gate) @ np.kron(gate, c.ONE)
    rho = w @ np.kron(launch, gh) @ w.conj().T

    def hit(det):
        return np.trace(np.kron(I9, det) @ rho, axis1=-2, axis2=-1).real.mean()

    positive = u @ rec @ u.conj().T
    negative = u @ rec.conj() @ u.conj().T
    expect = c.frequencies(effective, "D", "H", turns)
    np.testing.assert_allclose(
        [hit(positive), hit(negative)], expect[:2], atol=1e-14, rtol=0
    )
    assert abs(hit(positive.conj()) - hit(negative)) > 1e-4


def reverse(gh, launch):
    """D,G,H,I in path order. D-C and D-E each mix with a fresh bystander."""
    gate = (I9 + 1j * c.SWAP) / np.sqrt(2)
    dg = np.kron(gate, I9)
    gh_turn = np.kron(c.ONE, np.kron(gate, c.ONE))
    gi = gh_turn.reshape((3,) * 8).swapaxes(2, 3).swapaxes(6, 7).reshape(81, 81)
    w = gi @ gh_turn @ dg
    state = w @ np.kron(np.kron(c.MIXED, gh), launch) @ w.conj().T
    for _ in range(2):
        rest = np.trace(state.reshape(-1, 3, 27, 3, 27), axis1=1, axis2=3)
        state = (state + np.kron(c.MIXED, rest)) / 2
    final = dg @ state @ dg.conj().T
    return np.trace(final.reshape(-1, 3, 27, 3, 27), axis1=2, axis2=4)


def test_reverse_at_six_covers_every_odd_fraction():
    # D-G odd after the first two visits. Keep integer real/imaginary parts.
    w = I9 + 1j * c.SWAP
    both = np.kron(c.ONE, w) @ np.kron(w, c.ONE)
    measured = np.kron(2 * c.ODD, c.ONE)
    for p, sector in enumerate((EVEN, c.ODD)):
        init = np.kron(c.ONE, 2 * sector)
        num = np.trace(measured @ both @ init @ both.conj().T)
        assert 12 * num == (1 + 9 * p) * 8 * np.trace(init)
        effective = F(1, 3) + (F(1 + 9 * p, 12) - F(1, 3)) / 4
        gain = (1 + 3 * effective) / 8
        assert gain == F(29 + 9 * p, 128)
        # Independent direct density calculation, all nine I input matrix units.
        units = I9.reshape(9, 3, 3)
        expected = (
            float(gain) * units
            + (1 - float(gain)) * units.trace(axis1=1, axis2=2)[:, None, None] * c.MIXED
        )
        np.testing.assert_allclose(
            reverse(c.invariant(p), units), expected, atol=1e-14, rtol=0
        )
        contrasts = []
        for angle in (0, pi / 2, pi):
            turns = c.turns(c.ports(), angle)
            incoming = turns["I"] @ c.COLOUR @ turns["I"].conj().T
            r = turns["D"] @ c.COLOUR @ turns["D"].conj().T
            out = reverse(c.invariant(p), incoming)
            contrasts.append(np.einsum("aji,aij->a", r - r.conj(), out).real.mean())
        ref, quarter, half = contrasts
        assert abs(ref - float(gain)) < 1e-14
        assert (
            abs((9 - 3 * (4 * quarter - half) / ref) / 4 - (2 + 2 / np.sqrt(5))) < 1e-13
        )
