"""Exact central Einstein freedom at fixed labelled shells, checked in coordinates."""

import numpy as np
import sympy as sy

from .. import cross


def test_arbitrary_central_tensor_keeping_labelled_shells():
    eta = sy.diag(-1, 1, 1, 1)
    Y = sy.Matrix(sy.symbols("y:4"))
    q = sy.symbols("q:10")
    Q = sy.zeros(4)
    k = 0
    for i in range(4):
        for j in range(i, 4):
            Q[i, j] = Q[j, i] = q[k]
            k += 1
    A = Q - eta * sy.trace(eta * Q) / 3
    D = eta * Y
    h = (D * (A * Y).T + (A * Y) * D.T) / 2
    assert all(value.subs(dict.fromkeys(Y, 0)) == 0 for value in h)
    assert all(value.diff(y).subs(dict.fromkeys(Y, 0)) == 0 for y in Y for value in h)
    # Every generator of the tangent hyperplane to Y^2 has zero restriction.
    for i in range(3):
        for j in range(i + 1, 4):
            direction = sy.eye(4)[:, i] * D[j] - sy.eye(4)[:, j] * D[i]
            assert sy.expand(direction.dot(h * direction)) == 0
    assert all(
        sy.expand(a) == 0 for a in h * Y - (Y.dot(A * Y) * D + Y.dot(D) * A * Y) / 2
    )
    ric = sy.Matrix(
        4,
        4,
        lambda i, j: sum(
            eta[k, k]
            * (
                h[k, j].diff(Y[i], Y[k])
                + h[k, i].diff(Y[j], Y[k])
                - h[i, j].diff(Y[k], 2)
                - h[k, k].diff(Y[i], Y[j])
            )
            / 2
            for k in range(4)
        ),
    )
    assert sy.simplify(ric - eta * sy.trace(eta * ric) / 2 - Q) == sy.zeros(4)


def test_finite_perturbation_in_a_curved_chart_and_two_sides():
    rng = np.random.default_rng(20261217)
    eta = cross.ETA
    o = np.zeros(4)
    for _ in range(4):
        T = rng.normal(size=(4, 4))
        J = (T + T.T) / 2
        A = J - eta * np.trace(eta @ J) / 3
        for sign in (1, -1):

            def ground(y, sign=sign):
                return cross.graph(y)[-1] * np.exp(sign * (y[0] + y[2] + y[1] ** 2))

            def shifted(y, A=A, ground=ground):
                term = np.outer(eta @ y, A @ y)
                return ground(y) + (term + term.T) / 2

            delta = cross.einstein(shifted, o, 0.002) - cross.einstein(ground, o, 0.002)
            np.testing.assert_allclose(delta, J, rtol=0, atol=1e-9)
            for s in (0.1, 0.2):
                ray = s * np.array([1.0, 0.6, 0.8, 0.0])
                m = shifted(ray)
                grad = eta @ ray
                k = np.linalg.solve(m, grad)
                np.testing.assert_allclose(k / k[0], ray / s, rtol=0, atol=2e-14)
                assert abs(k @ grad) < 2e-15
                U = np.array(
                    [[0.6, 1.0, 0.0, 0.0], [0.8, 0.0, 1.0, 0.0], [0.0, 0.0, 0.0, 1.0]]
                )
                np.testing.assert_allclose(
                    U @ m @ U.T, U @ ground(ray) @ U.T, rtol=0, atol=3e-15
                )
