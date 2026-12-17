"""Direct schedule, independent spectral control and stability of the signed inverse."""

import json
from itertools import pairwise
from math import pi

import numpy as np
from flint import arb, ctx
from scipy.linalg import expm

from . import cut_modes as m


def test_native_and_receipt():
    saved = json.loads(m.OUT.read_bytes())
    row = m.report()
    for key, value in row.items():
        if key in ("held", "inputs"):
            for name, data in value.items():
                np.testing.assert_allclose(data, saved[key][name], rtol=0, atol=2e-11)
        elif key == "manifest":
            assert value == saved[key]
        else:
            np.testing.assert_allclose(value, saved[key], rtol=0, atol=2e-11)
    assert max(row["sign_predictions"][:-1]) < 0.165
    np.testing.assert_allclose(row["inputs"]["colour"], [0.5] * 3, rtol=0, atol=1e-13)
    for k in ("K_over_g", "mode_matrix"):
        np.testing.assert_allclose(row[k], np.eye(3) / (27 * pi), rtol=0, atol=1e-12)
    held = row["held"]
    assert abs(held["strict"] - held["predict"]) < 1e-11
    assert held["rival"] - held["strict"] > 0.19


def alternate(n, charge, exposure=(1, 1, 1)):
    # Build the rival directly on four lower locations with static end balances.
    low = np.array([[-3 * int(x <= j) for j in range(3)] for x in range(4)])
    fields = low + np.cumsum(n)[:3]
    offset = np.diag(low @ (np.eye(3) - charge) @ low.T)
    price = (np.diag(fields @ charge @ fields.T) + offset) / 108
    schedule = []
    for left, right in pairwise(np.eye(4)):
        swap_term = np.outer(left - right, left - right) * (pi / 4)
        schedule.append(
            expm(-1j * exposure[len(schedule)] * (np.diag(price) + swap_term))
        )
    return schedule


def test_nondiagonal_control():
    kernel = np.eye(3) - (np.eye(3, k=1) + np.eye(3, k=-1)) / 4
    old = alternate(m.ROOT, np.eye(3))
    gates = alternate(m.ROOT, kernel)
    np.testing.assert_allclose(gates, old, rtol=0, atol=1e-13)
    data = m.inputs()
    for key, seats in (("midpoint", [3] * 3), ("vertex", range(4))):
        for i, j in enumerate(seats):
            steps = alternate(m.background(i, j), kernel)
            data[key][i] = [float(abs(u[k, k + 1]) ** 2) for k, u in enumerate(steps)]
    _, _, fitted, _ = m.inverse(data)
    # Some vertices have exactly zero price contrast in this control.
    np.testing.assert_allclose(fitted, kernel / (27 * pi), rtol=0, atol=2e-7)
    a, b, c = alternate(m.CHECK, kernel)
    end = np.linalg.matrix_power(c @ b @ a, 3) @ (np.eye(4)[1] - np.eye(4)[0])
    assert abs(abs(end[2]) ** 2 / 2 - m.report()["held"]["rival"]) < 1e-11


def test_sensitivity():
    data = m.inputs()
    g, v, _, _ = m.inverse(data)
    assert max(abs(g - pi / 4)) < 1e-14
    assert np.min(np.abs(v)) > 0.01768 and np.max(np.abs(v)) < 0.05306
    with ctx.workprec(128):
        err = arb("1e-7")
        g_lo, g_hi = arb(".78"), arb(".786")
        for p in (arb("0.5") - err, arb("0.5") + err):
            assert abs(p.sqrt().asin() - arb.pi() / 4) < 2 * err
        end = arb(".8")
        assert (g_hi * end.sin() / end) ** 2 < 0.4996
        assert g_lo**4 * (1 - end**2 / 6) ** 2 / 3 > arb(".098")
        d2 = 3 * err / arb(".098")
        d = arb(".01768")
        assert d - (d**2 - d2).sqrt() < arb(".00009")
        assert 6 * d2 < 2 * d * d
        for turns, amplification, bound in ((6, 1, ".0014"), (9, 2, ".004")):
            dd = (
                g_hi * amplification * arb(".00009")
                + amplification * arb(".05306") * 2 * err
            )
            assert turns * (2 * err + 3 * dd) + err < arb(bound)


def test_separate_exposures():
    scale = [0.92, 1.07, 1.13]
    data = {"colour": np.sin(np.array(scale) * pi / 4) ** 2}
    for key, seats in (("midpoint", [3] * 3), ("vertex", range(4))):
        data[key] = []
        for i, j in enumerate(seats):
            steps = alternate(m.background(i, j), np.eye(3), scale)
            data[key].append(
                [float(abs(u[k, k + 1]) ** 2) for k, u in enumerate(steps)]
            )
    a, b, c = alternate(m.ROOT, np.eye(3), scale)
    data["late"] = float(abs(((c @ b @ a) @ (c @ b @ a))[2, 0]) ** 2)
    _, _, found, _ = m.inverse(data)
    np.testing.assert_allclose(found, np.eye(3) / (27 * pi), rtol=0, atol=1e-12)
