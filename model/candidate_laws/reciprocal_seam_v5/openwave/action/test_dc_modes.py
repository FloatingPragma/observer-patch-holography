"""Check the World preparation, native terminal shots and static field projection."""

import json
from itertools import product

import numpy as np
from flint import acb, acb_mat, arb, ctx

from . import dc_modes as m


def test_ordinary_readings():
    data = m.report()
    old = json.loads(m.OUT.read_text())
    assert data["registration"] == old["registration"]
    for field in ("calibration", "linear_prediction_C", "mixed_coefficients_C"):
        np.testing.assert_allclose(data[field], old[field], rtol=0, atol=2e-12)
    for row, saved in zip(data["modes"], old["modes"], strict=True):
        for field in ("late", "prediction", "active_only"):
            np.testing.assert_allclose(row[field], saved[field], rtol=0, atol=2e-12)
        np.testing.assert_allclose(row["late"], row["prediction"], rtol=0, atol=5e-8)
        for arm, stored in zip(row["rates"], saved["rates"], strict=True):
            assert list(arm["bias"]) == stored["bias"]
            assert arm["parked"] == stored["parked"]
            for field in ("first", "late", "prediction", "active_only"):
                np.testing.assert_allclose(
                    arm[field], stored[field], rtol=0, atol=2e-12
                )
    left, right = data["modes"][2]["rates"]
    # The held remote setting never moves either of C's parked neighbours.
    for side in left, right:
        assert side["parked"][1][-1] == 4  # 1106
        assert side["parked"][2] == [1, 4]  # 1119, 1117
    assert min(data["mixed_coefficients_C"]) > 0.0033
    assert data["separate_arms_residual_C"] > 0.00721
    assert (
        abs(data["separate_arms_residual_C"] - old["separate_arms_residual_C"]) < 2e-12
    )


def test_one_contrast_cancels_every_separate_parked_arm():
    from sympy import Matrix

    grid = list(product((-1, 0, 1), repeat=2))
    states = [m.prepare(h)[1] for h in grid]
    # Each column is a particular parked stock string on just one arm.
    columns = []
    for j in range(3):
        for setting in sorted({tuple(s[j]) for s in states}):
            columns.append([int(tuple(s[j]) == setting) for s in states])
    design = Matrix(columns)
    assert design.rank() == 8
    terms = {(1, 1): 1, (1, 0): -1, (0, 1): -1}
    weights = Matrix([terms.get((x, y), 0) - terms.get((-x, -y), 0) for x, y in grid])
    assert (design * weights).is_zero_matrix


def copied(h):
    # One complete list on each sharp alternative. Marking both terminal
    # placements after each list composes this same stochastic matrix.
    rows = []
    for k in range(3):
        word = [1, 1, 1]
        word[m.SLOTS[k]] = 5
        launch = m.law.primary(word, m.LINKS, m.BASE[k] + h)
        out = m.law.distribution(m.law.release(launch, m.LINKS, 2))
        rows.append([sum(p for (w, _), p in out.items() if w[i] == 5) for i in m.SLOTS])
    return np.array(rows)


def test_every_copied_transition_and_first_record():
    g, chi = m.strict_price.decode(*json.loads(m.OUT.read_text())["calibration"])
    for x, y in m.MODES:
        p = copied((x, y))
        np.testing.assert_allclose(p, copied((-x, -y)), rtol=0, atol=1e-13)
        for control in False, True:
            u = m.step((x, y), g, chi, active_only=control)
            np.testing.assert_allclose(p, abs(u.T) ** 2, rtol=0, atol=1e-13)


def projection(h, idle):
    """Compute the DC probabilities by an interval projection, without eigenvectors."""
    identity = acb_mat(np.eye(3, dtype=int).tolist())
    u = identity
    for k in (0, 1):
        gen = acb_mat(3, 3)
        for i in range(3):
            price = sum(
                (a + (2 if i > j else -2)) ** 2
                for j, a in enumerate(h)
                if idle or j == k
            )
            gen[i, i] = arb(price) / 108
        for i in (k, k + 1):
            gen[i, i] += arb.pi() / 4
            gen[i, 2 * k + 1 - i] = -arb.pi() / 4
        u = (acb(0, -1) * gen).exp() * u
    stars = [identity, u.conjugate().transpose(), u]
    basis = [identity, u, stars[1]]
    gram = acb_mat([[(s * b).trace() for b in basis] for s in stars])
    weights = gram.solve(acb_mat([[s[1, 1]] for s in stars]))
    return [
        sum(weights[i, 0] * b[j, j] for i, b in enumerate(basis)).real for j in (0, 2)
    ]


def test_static_prediction_and_precision():
    data = json.loads(m.OUT.read_text())
    with ctx.workprec(160):
        p, a = [arb(x, 1e-7) for x in data["calibration"]]
        t = (a - arb(1) / 2) / p
        norm = (1 + t**2).sqrt()
        g = (p.sqrt() * norm).asin() / norm
        chi = 2 * g * t / 9
        per_layer = abs(g - arb.pi() / 4) + 8 * abs(chi - 1 / arb(108))
        assert per_layer < 4.5e-7
        gap = (2 - arb(7).sqrt() / 2).sqrt() - 32 / arb(108)
        assert gap > 0.52
        leakage = (2 / (16 * gap)) ** 8
        assert leakage < 1.2e-5
        assert 4 * (leakage + 244 * per_layer + 0.0001) < 0.0009
        for row in data["modes"]:
            for arm in row["rates"]:
                for key in ("prediction", "active_only"):
                    p = projection(arm["bias"], key == "prediction")
                    for read, val in zip(arm[key], p, strict=True):
                        assert abs(read - val) < 1e-12
        low, high, remote, local = [r["prediction"][1] for r in data["modes"]]
        assert (low - high) / 2 - remote > 0.00388
        assert (low + high) / 2 - local > 0.00332
        assert remote - data["modes"][2]["active_only"][1] < -0.013
