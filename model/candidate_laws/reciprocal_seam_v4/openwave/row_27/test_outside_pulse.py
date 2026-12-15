"""Use first-colour launches on fresh copies, without excluding any outcomes."""

import json

import numpy as np

from . import outside_pulse as x


def test_replay_and_first_visits():
    receipt = json.loads(x.OUT.read_text())
    actual = x.report()
    for k, arms in receipt["arms"].items():
        assert np.max(abs(np.asarray(arms) - actual["arms"][k])) <= 1
        c, s = x.trans(arms)
        for y in c, s:
            np.testing.assert_array_equal(
                (abs(y) > 1e-8).argmax(axis=1) + 1, [[2, 3, 4, 5, 3, 2]] * 2
            )
        np.testing.assert_allclose(
            s[:, ::2, :3], s[:, ::2, 5:2:-1], rtol=0, atol=2.1e-11
        )
        m = 3 * s[:, 1, 0] + 4 * c[:, 1, 5] / 3 - 4 * s[:, 1, 5]
        delta = x.h.tables()[1] * x.h.arms()[k]
        assert abs(np.diff(m)[0] - float(delta[1]) / 16) < 2e-10
        below, above = x.bounds(c, 3e-6)
        assert below > 1.010 or above < 0.988
        assert x.bounds(s, 2e-6)[0] < 1 < x.bounds(s, 2e-6)[1]


def test_forward_at_five():
    # Independent of the detector pullback. Use the smallest tag transfer.
    rho = x.s.reference() + x.h.density(x.h.arms()["total_fixed"]) / 32

    def step(a, edges):
        return x.s.step(x.s.step(a, edges).conj().T, edges).conj().T

    np.testing.assert_allclose(step(rho, x.s.A), rho.T, atol=2e-14)
    rows = x.ROWS[4]
    a = sum(rho[np.ix_(r, r)] for r in rows)
    tag, blank = np.zeros_like(rho), np.zeros_like(rho)
    tag[np.ix_(rows[0], rows[0])] = a
    for r in rows:
        blank[np.ix_(r, r)] = a / 3
    z = np.ones(len(rho), complex)
    z[rows[0]] = np.exp(1j * np.pi / 6)
    readings = []
    for launch in tag, blank, z[:, None] * rho * z.conj(), z.conj()[:, None] * rho * z:
        for edges in (x.s.A, x.s.B) * 2 + (x.s.A,):
            launch = step(launch, edges)
        readings.append(np.trace(launch[:243, :243]))
    np.testing.assert_allclose(
        readings, x.trial()[0, -1, 2] + x.trial()[1, -1, 2] / 32, rtol=0, atol=2e-14
    )


def test_two_count_effects():
    # Check all matrix entries, including preparations outside the stationary family.
    ident = np.eye(27)

    def odd(i, j):
        return (
            ident - ident[np.arange(27).reshape(3, 3, 3).swapaxes(i, j).ravel()]
        ) / 2

    left, m, f = odd(0, 1), odd(1, 2), odd(0, 2)
    d = 2j * (left @ m - m @ left)
    u = (ident - (1 + 1j) * left) @ (ident - (1 + 1j) * m)
    responses = np.zeros((3, 27, 27), complex)
    for b in x.h.one_visit.bases():
        for v in b.T:
            p = np.outer(v, v.conj())
            a = np.kron(p, np.eye(9))
            r = np.kron(np.eye(3), np.kron(p, np.eye(3)))
            q = u.conj().T @ a @ u
            t = u.conj().T @ r @ u
            responses[0] += -1j * (a @ t - t @ a)
            responses[1] += -1j * (r @ q - q @ r)
            effect = (r - ident / 3) @ q
            red = np.trace(effect.reshape((3,) * 6), axis1=1, axis2=4)
            responses[2] += 1.5 * np.einsum("acdf,be->abcdef", red, np.eye(3)).reshape(
                27, 27
            )
    np.testing.assert_allclose(
        responses / 12,
        [-ident / 6 + (left + f - d) / 4, (left - m) / 4 - d / 8, 3 * (ident - f) / 8],
        atol=1e-14,
    )
