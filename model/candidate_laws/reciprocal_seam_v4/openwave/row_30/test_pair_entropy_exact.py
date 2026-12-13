"""Exact per-attempt link records on the neutral ten-holder guide."""

import numpy as np
import sympy as s


def test_paired_records():
    # Work over Python integers with complex multiplication represented by
    # real blocks. The first ten coordinates give the real parts.
    n = 10
    e = np.eye(n, dtype=object)
    eye = np.eye(2 * n, dtype=object)
    imag = np.kron(np.array([[0, -1], [1, 0]], dtype=object), e)

    def lift(x):
        return np.kron(np.eye(2, dtype=object), x)

    def twice_visit(parity):
        exchange = e.copy()
        for j in range(parity, n - 1, 2):
            exchange[[j, j + 1]] = exchange[[j + 1, j]]
        swap = lift(exchange)
        return eye + swap + imag @ (swap - eye)

    a = twice_visit(0)
    u = twice_visit(1) @ a
    f = 4 * eye + imag @ u  # a=2A, u=4U, f=8F
    assert np.array_equal(u.T @ u, 16 * eye)
    # Ten independent complex powers certify simple spectrum by unitarity.
    # Include i times each power to project using the real Frobenius product.
    powers = [eye]
    for _ in range(n - 1):
        powers.append(u @ powers[-1])
    basis = np.stack(powers + [imag @ p for p in powers]).reshape(2 * n, -1)
    gram = s.Matrix((basis @ basis.T).tolist())
    sources = [eye]
    for j in (0, 1):
        h = np.outer(e[j], e[-1 - j])
        sources.append(lift(h + h.T))
    filtered = np.stack([f @ x @ f.T for x in sources])
    moments = basis @ filtered.reshape(3, -1).T
    coefficients = gram.inv() * s.Matrix(moments.tolist())
    scale = s.ilcm(*(c.q for c in coefficients))
    integers = np.array([int(c * scale) for c in coefficients], dtype=object)
    projected = integers.reshape(2 * n, 3).T @ basis
    assert np.array_equal(basis @ projected.T, int(scale) * moments)

    # Column order is the uniform input, then the s and t derivatives.
    weights = [16 - (j - 5) ** 2 for j in range(1, n)]
    assert sum(weights) == 84
    result = []
    for col, rho in enumerate(projected.reshape(3, 2 * n, 2 * n)):
        assert np.array_equal(rho.T, rho) and np.array_equal(u @ rho, rho @ u)
        denominator = 64 * scale * (n if col == 0 else 1)
        success = s.Rational(np.trace(rho[:n, :n]), denominator)
        failure = int(col == 0) - success
        total = s.zeros(4, 1)
        for j, w in enumerate(weights):
            # Read each link immediately before its own visit.
            r = 4 * rho if j % 2 == 0 else a @ rho @ a.T
            hit = s.Rational(r[j, j] + r[j + 1, j + 1], 4 * denominator)
            cross = s.Rational(r[j, j + 1] + r[j + 1, j], 4 * denominator)
            rates = s.Matrix(
                [failure, success - hit, (hit + cross) / 2, (hit - cross) / 2]
            )
            assert sum(rates) == int(col == 0)
            if col == 0 and w:
                assert 40 * rates == s.Matrix([10, 24, 3, 3])
            total += w * rates
        result.append(total / sum(weights))

    # Rows are failure, neither, even and odd. Weights sum to 84/16.
    records = s.Matrix.hstack(*result)
    assert 4200 * records[:, 1:] == s.Matrix([[0, 0], [-71, -51], [76, 66], [-5, -15]])
