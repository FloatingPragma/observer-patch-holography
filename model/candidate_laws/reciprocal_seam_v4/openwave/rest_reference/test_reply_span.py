"""Exact replay bounds for sharp replies on a three-seat Level 202 registration."""

import json
from itertools import product

from flint import acb, acb_mat, arb, arb_mat, ctx
import numpy as np

from . import reply_span as s


def adj(m):
    return m.transpose().conjugate()


def flat(m):
    z = [m[i, j] * arb(2).sqrt() for i, j in ((0, 1), (0, 2), (1, 2))]
    return [m[i, i].real for i in range(3)] + [a.real for a in z] + [a.imag for a in z]


def exact(field):
    # Same flux differences, removing only an overall phase.
    g = arb.pi() / 4
    d = arb(2 * field + 3) / 36
    a = (acb_mat([[g, -g, 0], [-g, g + d, 0], [0, 0, 0]]) * acb(0, -1)).exp()
    b = (acb_mat([[0, 0, 0], [0, g + d, -g], [0, -g, g]]) * acb(0, -1)).exp()
    F = b * a
    P = acb_mat([[0, 0, 0], [0, 0, 0], [0, 0, 1]])
    N = acb_mat([[1, 0, 0], [0, 1, 0], [0, 0, 0]])
    IDENTITY = P + N
    effects = [flat(IDENTITY)]
    for times in s.TIMES:
        U = IDENTITY
        t = 0
        for n in times:
            for _ in range(n - t):
                U = F * U
            effects.append(flat(adj(U) * P * U))
            U = N * U
            t = n
    design = arb_mat(effects)
    assert abs(design.det()) > arb(".00014")
    inv = design.inv()
    for signs in product((-1, 1), repeat=8):
        hit = inv * arb_mat([[x] for x in (0, *signs)])
        assert sum(hit[j, 0] ** 2 for j in range(9)) < 39**2

    # Sharp launch at the monitored seat.
    def likelihood(word):
        ray = acb_mat([[0], [0], [1]])
        for letter in word:
            ray = {"y": P, "n": N, "w": IDENTITY}[letter] * F * ray
        return (adj(ray) * ray)[0, 0].real

    H = arb_mat([[likelihood(u + v) for v in s.SUFFIXES] for u in s.PREFIXES])
    assert H.det() > arb("2.9e-7")
    inv = H.inv()
    for signs in product((-1, 1), repeat=9):
        row = arb_mat([signs]) * inv
        assert sum(abs(row[0, i]) for i in range(9)) < 500

    z = F[2, 2] - sum(F[j, j] for j in range(3)) / 3
    w = F * (acb(0, 1) * z.conjugate() / abs(z))
    x = (w + adj(w)) * acb("0.5")
    x = x - IDENTITY * (sum(x[j, j] for j in range(3)) / 3)
    for j in range(3):
        assert sum(abs(x[j, k]) for k in range(3)) < arb(".5")
    u = F * F * N
    assert (u * x * adj(u))[2, 2].real > arb(".061")


def test_interval_bounds():
    with ctx.workprec(128):
        for field in (-1, 0):
            exact(field)


def test_observers_and_held_traces():
    receipt = json.loads(s.OUT.read_text())
    data = s.report()
    assert data["manifest"] == receipt["manifest"]
    for p, old in zip(data["panels"], receipt["panels"], strict=True):
        assert p["field"] == old["field"] and p["sites"] == old["sites"]
        _, (a, b) = s.guide(p["field"])
        F = b @ a
        for x, row, ref in zip(s.launches(F), p["cases"], old["cases"], strict=True):
            for key in row:
                for r, v in zip(row[key], ref[key], strict=True):
                    np.testing.assert_allclose(r, v, rtol=0, atol=1e-12)
            for step in [s.IDENTITY, a, F]:
                np.testing.assert_allclose(
                    (step @ x @ step.conj().T).diagonal(),
                    np.ones(3) / 3,
                    atol=1e-13,
                    rtol=0,
                )
            np.testing.assert_allclose(F @ x @ F.conj().T, x, atol=1e-13, rtol=0)
        first, second = p["cases"]
        np.testing.assert_allclose(
            first["adjacent"], second["adjacent"], atol=1e-13, rtol=0
        )
        assert first["skip"][1] - second["skip"][1] > 0.061
        for key, table in p["blocks"].items():
            np.testing.assert_allclose(table, old["blocks"][key], rtol=0, atol=1e-12)
        for word, r in p["held"].items():
            assert abs(r["predicted"] - r["observed"]) < 1e-12
            for k, x in r.items():
                assert abs(x - old["held"][word][k]) < 1e-12
