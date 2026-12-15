"""Clock profiles compatible with the signed six-holder action derivative."""

from fractions import Fraction

import numpy as np

from . import exterior_balance as end, price_cycle as price, six_radii as m

LAYERS = ((1, 3), (0, 2, 4), (1, 3), (0, 2, 4))
WEIGHTS = ((0, 0), (-0.5, 1, -0.5), (0.5, 0.5), (1, 0, 1))
SCHEDULE = (m.A, m.B, m.A, m.B)
LEFT_A = ((1, -1), (0, 1, -1), (0, 1), (0, 0, 2))
LEFT_B = ((-1, 1, 0), (1, 0), (2, 0, 0))


def determinant(g):
    """Exact positive pivots of the small Gram matrix."""
    a = [[Fraction(float(x)) for x in row] for row in g]
    det = Fraction(1)
    for i, row in enumerate(a):
        assert row[i] > 0
        det *= row[i]
        for tail in a[i + 1 :]:
            z = tail[i] / row[i]
            for j in range(i, len(a)):
                tail[j] -= z * row[j]
    return det


def test_unique_signed_profile():
    ops = []
    v = m.EYE
    for edges, u in zip(LAYERS, SCHEDULE, strict=True):
        ops.extend(v.conj().T @ m.P[j] @ v for j in edges)
        v = u @ v
    g = np.array([[np.vdot(x, y).real for y in ops] for x in ops])
    assert determinant(g) == Fraction(35175, 2**20)
    assert determinant(g[2:, 2:]) == Fraction(675, 4096)


def test_individual_active_derivatives():
    """Every colour column, at either origin. Electric phases are common."""
    from . import test_pair_pressure as full

    schedule = (full.A, full.B, full.A, full.B)
    for origin, left in ((0, LEFT_B), (1, LEFT_A)):
        right = tuple(row[::-1] for row in left)
        for lrow, rrow, mean in zip(left, right, WEIGHTS[1 - origin :], strict=True):
            np.testing.assert_array_equal(np.add(lrow, rrow), np.multiply(2, mean))
        for j, rows in enumerate((left, right), start=2):
            v = full.IDENTITY
            derivative = full.ZERO
            for edges, layer, row in zip(
                LAYERS[1 - origin :], schedule[1 - origin :], rows, strict=True
            ):
                change = sum(w * full.P[k] for k, w in zip(edges, row, strict=True))
                assert not (layer @ change - change @ layer).count_nonzero()
                derivative = derivative + full.adj(v) @ change @ v
                v = layer @ v
            op = full.scores(origin)[0][j]
            assert not (derivative - op).count_nonzero()


def test_stationary_group_totals():
    # Twelve times each launch is integral.
    ref, *shifts = [np.rint(12 * rho) for _, rho in m.launches()]
    for u in (m.A, m.B):
        for x in (ref, *shifts):
            np.testing.assert_array_equal(u @ x @ u.conj().T, x)
    delta = np.array([[np.vdot(p, rho - ref).real for p in m.P] for rho in shifts[:3]])
    np.testing.assert_array_equal(
        delta, [[1, 0, 0, 0, 1], [0, 1, 0, 1, 0], [0, 0, 2, 0, 0]]
    )
    for edges, weights in zip(LAYERS, WEIGHTS, strict=True):
        assert tuple(weights[::-1]) == weights
    response = sum(
        delta[:, list(edges)] @ weights
        for edges, weights in zip(LAYERS, WEIGHTS, strict=True)
    )
    np.testing.assert_array_equal(response, [1, 1, 2])


def test_two_prepared_launches():
    # Raw repeats before each native visit and independent mismatch flags.
    tag = np.array([1, 1, -1, 1, 1, 0])
    first = m.B.conj().T @ tag
    second = m.B.conj().T @ m.A.conj().T @ tag
    target = [
        [[4, 1], [0, 8, 2], [8, 0], [4, 4, 2]],
        [[4, 1], [4, 4, 2], [8, 0], [0, 8, 2]],
    ]
    v, u, w = end.detector()
    matches = (v + 4 * u + w) / 54
    splits = (((13, 21), (24, 10)), ((9, 5), (8, 6)))
    for i, launch in enumerate((first, second)):
        y = np.zeros(729, complex)
        y[3 ** np.arange(5, -1, -1)] = m.A.conj().T @ launch
        for j, form in enumerate((LEFT_A, LEFT_B)):
            for side in (0, 1):
                value = sum(
                    np.dot(row[::-1] if side else row, p)
                    for row, p in zip(form, target[i][j:], strict=True)
                )
                assert value == splits[i][j][side]
        for t, (edges, expected) in enumerate(zip(LAYERS, target[i], strict=True)):
            rho = np.outer(y, y.conj()) / 5
            odds = [3 - 4 * np.mean(price.repeat(rho, j)) for j in edges]
            np.testing.assert_allclose(
                20 * np.array(odds), expected, atol=2e-12, rtol=0
            )
            if t == 1:
                inside = price.jr.marginal(rho, price.CORE)
                score = 17 - 432 * np.vdot(matches, inside)
                assert abs(score - (17, 7)[i] / 20) < 1e-12
                for side, match in enumerate((v, w)):
                    individual = 17 - 432 * np.vdot((match + 2 * u) / 27, inside)
                    assert abs(individual - splits[i][1][side] / 20) < 1e-12
            y = price.wall.turn(y, edges)
    # A static spatial pattern plus arbitrary visit offsets gives zero contrast.
    totals = np.zeros(5, int)
    for edges, a, b in zip(LAYERS, *target, strict=True):
        assert sum(a) == sum(b)
        totals[list(edges)] += np.subtract(a, b)
    assert not totals.any()


def test_endpoint_assignments_and_disagreement():
    # h extra initial A visits, d half the largest pair discrepancy.
    for h in (0, 1):
        d = Fraction(1, 8 + 4 * h)
        triples = [
            (0, d, -d),
            (Fraction(-1, 2) - d, Fraction(-1, 2) + d, 1),
            (
                1 + (1 - h) * d,
                Fraction(1, 2) + d,
                Fraction(1, 2) - d,
            ),
            (1 - d, 1 + d, 0),
        ][1 - h :]
        elapsed = [0] * 6
        disagreements = []
        for v, edges, row in zip(
            triples, LAYERS[1 - h :], WEIGHTS[1 - h :], strict=True
        ):
            x = v + v[::-1]
            elapsed = [a + b for a, b in zip(elapsed, x, strict=True)]
            for j, z in zip(edges, row, strict=True):
                assert (x[j] + x[j + 1]) / 2 == z
                disagreements.append(abs(x[j] - x[j + 1]))
        assert len(set(elapsed)) == 1
        assert elapsed[0] == Fraction(3, 2) - (1 + h) * d
        assert max(disagreements) == 2 * d == Fraction(1, 4 + 2 * h)
