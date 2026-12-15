"""Longitudinal variations from active exchanges on the six live holders."""

import json

import numpy as np
import sympy as sp
from sympy import Matrix, Rational

from . import six_way, steady_source, steady_strain as st, steady_window as w

# Coefficients in the full permutation algebra, real and imaginary parts.
P = np.zeros((2, len(w.GROUP), 5))
for j, swap in enumerate(w.SWAP):
    P[0, 0, j] = 0.5
    P[0, w.LOC[swap], j] = -0.5


def pull(x, parity):
    for j in range(parity, 5, 2):
        x = w.twice(x, j) / 2
    return x


def local(parity):
    q = np.zeros((2, len(w.GROUP), 6))
    d = np.zeros_like(q)
    q[:, :, 0] = 2 * P[:, :, 0]
    q[:, :, -1] = 2 * P[:, :, -1]
    for i in range(1, 5):
        a = i - (i - parity) % 2
        b = 2 * i - 1 - a
        q[:, :, i] = P[:, :, a] + w.twice(P[:, :, b], a)
    for i in range(parity, 5, 2):
        d[:, :, i : i + 2] = P[:, :, i : i + 1]
    m = q * np.where(np.arange(6) % 2 == parity, -1, 1)
    k = np.zeros((2, len(w.GROUP), 7))
    k[:, :, 0] = 2 * d[:, :, 0]
    k[:, :, -1] = 2 * d[:, :, -1]
    for i in range(5):
        if i % 2 == parity:
            k[:, :, i + 1] = -2 * P[:, :, i]
        else:
            k[:, :, i + 1] = (q - d)[:, :, i : i + 2].sum(axis=2)
    return q, m, k


def test_every_impulse_on_all_permutation_coefficients():
    # Every local impulse in any history starts at one of these two cuts.
    for parity, first in enumerate(("B", "A")):
        q, m, k = local(parity)
        q1, m1, _ = local(1 - parity)
        targets = (
            (q + pull(q1, parity)) / 2,
            -(k[:, :, :-1] + k[:, :, 1:]) / 2,
            -(m + pull(m1, parity)) / 2,
        )
        prices = []
        for t in range(7):
            term = P
            for age in reversed(range(t)):
                term = pull(term, (parity + age) % 2)
            prices.append(term)
        # Powers of two only. The largest visit has at most 15 prior turns.
        for channel, target in enumerate(targets):
            for i in range(6):
                fields = np.zeros((3, 1, 6))
                fields[channel, 0, i] = 1
                gains = 4 * st.weights(fields, first)
                direct = np.einsum("te,tije->ij", gains, prices)
                np.testing.assert_array_equal(direct, target[:, :, i])


def test_steady_discriminators():
    np.testing.assert_array_equal(
        [st.steady(i) for i in range(3)], [[1, 1, 1], [-1, 0, 0], [0, 0, 0]]
    )
    np.testing.assert_array_equal(
        [st.steady(i, walls=False) for i in range(3)], [[0, 1, 1], [0, 0, 0], [0, 0, 0]]
    )
    a = six_way.steady()
    u = Matrix([[1, 1, 1], [-1, 0, 0]])
    local_only = Matrix([[0, 3, 4], [0, 2, 1]]) / 5
    assert u * a[:3, :] == Matrix.vstack(a.row(3), -a.row(0))
    assert (u - local_only) * a[:3, :] == Matrix.zeros(2, 15)
    controls = six_way.controls()
    pulses = Matrix.hstack(controls["fixed_pressure"], controls["fixed_score"])
    y = u * a[:3, :] * pulses
    assert y[0, 1] == y[1, 0] == 0
    assert y[0, 0] > Rational(21123, 10**6) and y[1, 1] < -Rational(4953, 10**6)
    # The local rule is unique in this class, with even signed coefficients.
    assert (a[1:3, :] * pulses).det() != 0
    assert u - local_only == Matrix([[5, 2, 1], [-5, -2, -1]]) / 5
    receipt = json.loads(steady_source.OUT.read_text())
    for pair, expected in [("13", 0.006846058), ("14", 0.0)]:
        sign, opposite = [
            3 - 4 * np.array(x["repeat"]) / receipt["scale"]
            for x in receipt["arms"][pair]
        ]
        delta = (opposite - sign)[:3]
        np.testing.assert_allclose(
            np.asarray(u - local_only, float) @ delta,
            [expected, -expected],
            rtol=0,
            atol=1e-9,
        )


def test_half_transfer_from_locality_and_wall():
    # A new input just before B. Use the odd projector itself even in an
    # altered contact control, so the detector needs no choice of angle.
    basis = sp.eye(6)
    p = []
    for i in range(5):
        diff = basis[:, i] - basis[:, i + 1]
        p.append(diff * diff.T / 2)
    for angle, expected in ((sp.pi / 4, 0), (3 * sp.pi / 4, 0), (sp.pi / 6, 1)):
        g = [basis + (sp.cos(2 * angle) - sp.I * sp.sin(2 * angle) - 1) * o for o in p]
        r = sp.sin(angle) ** 2

        def odd(x, j):
            return sp.expand((x.H * p[j] * x)[0]) / 2

        outcomes = []
        for sign in [1, -1]:
            x = basis[:, 0] + sign * basis[:, 1]
            y = g[0] * g[2] * g[4] * x
            z = sp.expand(g[1] * g[3] * y)
            rates = [odd(x, 0), odd(x, 2), odd(y, 1), odd(z, 0)]
            assert rates == [
                int(sign < 0),
                0,
                sp.Rational(1, 4),
                r / 4 if sign > 0 else 1 - 3 * r / 4,
            ]
            outcomes.append(
                sum(a * b for a, b in zip((-2, 2, 2, 4), rates, strict=True))
            )
        assert outcomes[1] - outcomes[0] == 2 * (1 - 2 * r) == expected


def test_moving_flux_and_reversed_turn():
    # Sharp phases at 291 and 481. Passive incoming pair measurements
    # versus a direct isolated-triple score and the same score one turn later.
    eye = np.eye(6)
    p = np.array([np.outer(v, v) / 2 for v in np.diff(eye, axis=0)])
    probes = np.array([st.weights(v[:, None, None] * eye[2]) for v in np.eye(3)])
    np.testing.assert_array_equal(4 * np.abs(probes).sum(axis=(1, 2)), [6, 7, 5])
    for orient in (1, -1):
        t = eye - (1 + 1j * orient) * p
        for sign in (1, -1):
            x = eye[1] + sign * 1j * eye[3]
            rates = np.zeros((7, 5))
            q = []
            for time in range(7):
                if time < 2:
                    a = 1 + time
                    y = t[a] @ x
                    q.append(
                        (np.vdot(x, p[a] @ x) + 2 * np.vdot(y, p[3 - a] @ y)).real / 2
                    )
                for j in range(1 - time % 2, 5, 2):
                    rates[time, j] = np.vdot(x, p[j] @ x).real / 2
                    x = t[j] @ x
            got = 4 * np.einsum("ite,te->i", probes, rates)
            e = sum(q) / 2
            np.testing.assert_array_equal(
                got, [e, 2 * rates[0, 1] - e, (q[1] - q[0]) / 2]
            )
            np.testing.assert_array_equal(
                got, [0.5, 0, 0] if sign == orient else [1, -0.5, -0.5]
            )
