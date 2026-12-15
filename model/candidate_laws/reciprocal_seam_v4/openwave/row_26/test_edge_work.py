"""Independently enclose the common-ramp integrals using positive phase increments."""

import json

from flint import arb, ctx
import numpy as np
import sympy as sp

from . import edge_work as w

a = w.a


def test_modal_sums_and_held_entropies():
    assert w.receipt() == json.loads(w.OUT.read_bytes())
    weights = w.readings()
    work = w.integrate()
    o, v, _ = a.modes()
    np.testing.assert_allclose(work, w.integrate(64), rtol=0, atol=5e-13)
    np.testing.assert_allclose(work.sum(0), o, atol=5e-14)
    np.testing.assert_allclose(work.sum(1), np.pi / 2, atol=5e-14)
    np.testing.assert_allclose(
        weights,
        np.stack(
            [np.diag(v.conj().T @ x @ v).real / 7 for x in w.g.directions()], axis=1
        ),
        atol=5e-14,
    )
    # Checking endpoint rates alone would miss this response.
    assert np.max(abs(a.replay(v)[0] @ weights)) < 1e-12
    assert np.max((work @ weights)[:, 0]) < -0.0109
    for t in range(5, 9):
        assert w.regions.slopes(t, 0.5)[2, 0] > 0.0729
    angles = a.ANGLES.copy()
    angles[[0, 5]] = 0
    f = a.replay(np.eye(7), angles)[1]
    np.testing.assert_allclose(
        np.sort(-np.angle(np.linalg.eigvals(f))), w.leaves_first(), atol=1e-13
    )
    assert ((o - w.leaves_first()) @ weights)[0] > 0.0975


def pieces(s, t, z=1):
    delta = (s - 2) * (3 * s - 2) - t * t
    u = s * s + t * t
    q = (2 * z - 2 * s) * delta - 2 * u * (2 - s)
    return delta, u, q, q * q - u * delta * delta


def test_tree_polynomial_and_weights():
    assert a.EDGES == ("CD", "BF", "DE", "AB", "DG", "BC")
    b = sp.Matrix((a.D.T @ a.D).astype(int))
    low = sp.Matrix(6, 6, lambda i, j: b[i, j] if i > j else 0)
    h = sp.I * (low - low.T)
    # Bounds the speed of the six ordered roots by 3.
    assert all((3 * b + h)[:j, :j].det() > 0 for j in range(1, 7))
    s, t, z = sp.symbols("s t z")
    m = 2 * sp.diag(z, 1, 1, 1, 1, z) + t * h - s * b
    delta, u, q, det = pieces(s, t, z)
    assert sp.expand(m.det(method="domain-ge") - det) == 0
    inner = delta * q
    leaf = inner * u * ((2 - s) ** 2 + t**2) - 2 * (s - 1) * delta * det
    for i in range(6):
        c = m.minor_submatrix(i, i).det(method="domain-ge")
        if i in (0, 5):
            assert sp.expand(c - inner) == 0
        else:
            assert sp.expand(c * delta**2 - leaf) == 0


def enclose(n):
    b, h = a.pencil()
    r = np.linalg.inv(np.linalg.cholesky(b))
    ts = np.arange(1, n + 1) / n
    approx = np.linalg.eigvalsh(
        2 * r @ r.T + ts[:, None, None] * (2j * r @ h.imag @ r.T)
    )[:, ::-1]
    inner = [arb(0)] * 6
    last = [arb(0)] * 6
    for i, guesses in enumerate(approx, 1):
        t = arb(i) / n
        interval = t.union(arb(i - 1) / n)
        prev = None
        for j, guess in enumerate(guesses):
            # Each sign bracket is checked independently of the numerical guess.
            x = arb(float(guess), 1e-10)
            lo, hi = x.lower(), x.upper()
            assert pieces(lo, t)[-1] * pieces(hi, t)[-1] < 0
            assert prev is None or hi < prev
            prev = lo
            phase = arb.pi() - 2 * (x / t).atan()
            assert phase > last[j]
            s = x + arb(0, 3) / n
            delta, u, _, _ = pieces(s, interval)
            c = 2 * u * ((s - 2) ** 2 + interval**2)
            frac = arb(0).union(arb(1) / 2)
            if c > 0:
                low, high = delta.abs_lower() ** 2, delta.abs_upper() ** 2
                frac = (low / (low + c.upper())).union(high / (high + c.lower())) / 2
            inner[j] += frac * (phase - last[j])
            last[j] = phase
    return last, inner


def test_certified_signs():
    with ctx.workprec(140):
        phases, inner = enclose(2048)
        staged = [arb(0)] * 2 + [
            arb.pi() - 2 * ((4 + sign * arb(7).sqrt()) / 3).atan()
            for sign in (1, 1, -1, -1)
        ]
        for axis, row in enumerate(w.g.HIDDEN):
            weights = []
            for phase in phases:
                weights.append(
                    (
                        int(row[0])
                        + sum(
                            int(row[2 * k - 1]) * (k * phase).cos()
                            - int(row[2 * k]) * (k * phase).sin()
                            for k in (1, 2, 3)
                        )
                    )
                    / 7
                )

            def project(values):
                return sum(a * b for a, b in zip(values, weights, strict=True))

            core = project(inner)
            leaf = (project(phases) - 2 * core) / 4
            if axis == 0:
                assert core < -0.008 and leaf < -0.008
                assert project(phases) - project(staged) > 0.0975
            else:
                assert core > 0.015 and leaf > 0.055
