"""Local joint inversion and an independent propagation control."""

import json

from flint import arb, arb_mat, ctx
import numpy as np

from . import stress_response as s


def base():
    beta = 2 * arb(2).log() / 3
    k = arb(3).sqrt() / 2
    x, y, end = [(-beta * t).exp() for t in (arb(3) / 2 - k, arb(3) / 2 + k, 3)]
    norm = 10 + 8 * (x + y) + end
    p = (4 * (x + y) + end) / norm
    return [arb(1), p, p, p, 3 * p + 8 * k * (y - x) / norm, end / norm]


def jacobian(x):
    rows = []

    def ball(b):
        return arb(b.numerator) / b.denominator

    for terms, (site, _) in zip(s.coefficients(), s.STOPS, strict=True):
        a, *g = terms

        def val(row):
            return sum(ball(c) * v for c, v in zip(row, x, strict=True))

        y = val(a)
        rows.append([*map(ball, a[1:]), *map(val, g), y * (site == 4), y * (site == 0)])
    return rows


def norm(m):
    return max(sum(abs(m[i, j]) for j in range(m.ncols())) for i in range(m.nrows()))


def test_first_window_and_uniform_certificates():
    assert [n for _, n in s.STOPS] == [
        6,
        10,
        11,
        14,
        15,
        18,
        19,
        22,
        23,
        26,
        27,
        30,
        31,
    ]
    assert all(sum(abs(c) for c in a[1:]) < 1 for a, *_ in s.coefficients())
    assert all(
        sum(abs(c) for g in row[1:] for c in g[1:]) < 8 for row in s.coefficients()
    )
    with ctx.workprec(192):
        rows = jacobian(base())
        # At the reference, allowing opposite tilts of the two inner turns
        # adds one observable direction beyond the other ten parameters.
        nuisance = [r[:6] + [r[6] + r[7]] + r[8:] for r in rows[:10]]
        assert abs(arb_mat(nuisance).det()) > arb("1e-8")
        assert arb_mat(rows[:11]).det() > arb("1.9e-10")
        x = base()
        x[4] -= arb(1) / 64
        assert arb_mat(jacobian(x)[:11]).det() < arb("-1.5e-11")
        # The whole family changes only Q. Bound the inverse by Neumann's series.
        z = [arb(i == 4) for i in range(6)]
        change = jacobian(z)
        for row in change:
            row[:5] = [arb(0)] * 5
        change_nuisance = [r[:6] + [r[6] + r[7]] + r[8:] for r in change[:10]]
        assert norm(arb_mat(nuisance).solve(arb_mat(change_nuisance))) < 18

        def check(values, slopes, n, size, drift, bound):
            a = arb_mat(values[:n])
            t = a.transpose()
            inv = (t * a).solve(t)
            assert norm(inv) < size
            assert norm(inv * arb_mat(slopes[:n])) < drift
            assert 64 * size <= bound * (64 - drift)

        for limits in [(12, 241, 24, 386), (13, 165, 15, 216)]:
            check(rows, change, *limits)
        # If L and R vary equally, one fewer nuisance direction is present.
        equal = [[r[0] + r[1], *r[2:]] for r in rows]
        equal_slope = [[r[0] + r[1], *r[2:]] for r in change]
        for limits in [(10, 585, 52, 3120), (11, 111, 13, 140), (13, 95, 12, 117)]:
            check(equal, equal_slope, *limits)
        # Finite deviations from each member, not just infinitesimal rank.
        assert 2 * 31**2 + 8 + 1 + 2 * 31 < 2000
        assert arb(1) / 216 - arb(2000) / 10**6 > arb(1) / 400


def test_direct_angular_response():
    # An independent 243-word computation uses no permutation expansion.
    rho = next(s.history.inputs())[1]
    moments = np.einsum("kij,ji->k", s.history.statistics(), rho).real
    matrix = s.design(moments)
    delta = 2**-19
    for j, d in enumerate(np.eye(4)):
        plus = s.shifted_rates(delta, rho, d)
        minus = s.shifted_rates(-delta, rho, d)
        np.testing.assert_allclose(
            (plus - minus) / (2 * delta), matrix[:, 5 + j], atol=3e-9, rtol=0
        )
    # Opposite inner changes have zero mean generator but a nonzero signal.
    assert abs(moments[1] - moments[2]) < 1e-13
    assert matrix[0, 6] - matrix[0, 7] < -0.038
    dx = np.zeros(11)
    dx[[3, 6, 7, 9, 10]] = [1, 1, -1, 0.23, -0.37]
    dx[4] = 2
    recovered = np.linalg.lstsq(matrix[:12], (matrix @ dx)[:12], rcond=None)[0]
    np.testing.assert_allclose(recovered, dx, atol=1e-11, rtol=0)


def test_source_and_held_last_stop():
    data = json.loads(s.OUT.read_bytes())
    replay = s.report()
    for field in ("scale", "columns", "holders", "reference_with_two_blanks"):
        assert data[field] == replay[field]
    for name, j in [("source", 3), ("sign", 4), ("opposed_angles", 6)]:
        row = replay["records"][name]
        for field, value in row.items():
            if field == "half_step":
                assert value == data["records"][name][field]
                continue
            np.testing.assert_allclose(
                value,
                data["records"][name][field],
                atol=2 if field.startswith("raw") else 2000,
                rtol=0,
            )
        target = np.eye(11)[j]
        if j == 6:
            target[7] = -1
            target[9:] = [0.25, -0.25]
        tol = 3e-5 if j == 6 else 5e-9
        np.testing.assert_allclose(
            np.array(row["estimated"]) / s.history.UNIT, target, atol=tol, rtol=0
        )
        assert abs(row["last_prediction"] - row["last_slope"]) / s.history.UNIT < tol


def test_direct_diagonal_control():
    from sympy import Matrix, Rational, sqrt, symbols, simplify

    t = symbols("t", real=True)
    a = (1 + 1 / sqrt(5)) / 2
    g = Matrix(
        [
            [1, sqrt(a**2 - t - t**2 / a), 0],
            [sqrt(a**2 - t - t**2 / a), a, a / 2 + t],
            [0, a / 2 + t, a],
        ]
    )
    assert simplify(g.det() - (1 - 1 / sqrt(5)) / 40) == 0
    assert simplify(g.trace().diff(t)) == 0
    for step in (-Rational(1, 64), 0, Rational(1, 64)):
        assert g.subs(t, step).is_positive_definite
    squared = g[1:, 1:].det() / 4
    assert (
        simplify(
            squared.diff(t).subs(t, 0) / (2 * sqrt(squared.subs(t, 0)))
            + 1 / (2 * sqrt(3))
        )
        == 0
    )
    assert simplify(sum(g[1:, 1:]) - 3 * a - 2 * t) == 0
