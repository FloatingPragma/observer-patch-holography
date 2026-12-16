"""Independent phase-bracket, action and material checks on the Q chart."""

import json
from fractions import Fraction as F
from itertools import product
from math import cos, pi, sin, sqrt

import numpy as np

from . import q_action as qa


def test_held_material_and_brackets():
    for data in (qa.report(), json.loads(qa.OUT.read_text())):
        rates = data["BC_rates"]
        for name, d in (("AC", 4 / 108), ("BD", 12 / 108)):
            g = pi / 4
            omega = sqrt(g**2 + d**2)
            p = (g * sin(omega) / omega) ** 2
            np.testing.assert_allclose(
                rates[name], [p, 0.5 - p * d / g], atol=2e-14, rtol=0
            )
        result = data["decoded"]
        np.testing.assert_allclose(
            [result["material"], result["Z"], result["BD_odd"]],
            [1 / 108, 1, rates["BD"][1]],
            rtol=0,
            atol=2e-14,
        )
        np.testing.assert_allclose(
            [result["phase_from_AB"], result["Z_from_AB"]],
            [1 / 6, 1],
            rtol=0,
            atol=2e-14,
        )
        np.testing.assert_allclose(
            data["AB_hits"],
            [(1 + v) / 2 for v in (cos(2 / 3), -cos(2 / 3), sin(2 / 3))],
            rtol=0,
            atol=2e-14,
        )
        assert F(result["field"]) == F(1, 108)
        assert F(data["held_self_slope"]) == -9
        for name, rows in data["Q_means"].items():
            q = F(2 * (int("A" in name) - int("D" in name)), 9)
            for key, slope in (("remote", 6), ("self", -9), ("AB", -3)):
                measured = list(map(F, rows[key]))
                assert measured == [q + slope * F(n, 6) for n in (-1, 0, 1)]


def test_symplectic_identity():
    # Use the two incident face rows with all their edges. The bracket
    # with Q after one step needs no row outside these two.
    p = qa.qr.apparatus()[0]
    graph = p.chart
    q = tuple(p.reg["panels"]["Q"]["tap"])
    faces = [graph.index[d] for d in (q, q[::-1])]
    edges = {tuple(sorted(d)) for f in faces for d in graph.boundary[f]}
    ab = tuple(p.faces["homes"][x] for x in "AB")
    rest = edges - {tuple(sorted(x)) for x in (q, qa.qr.CLOCK, ab)}
    cols = [q, qa.qr.CLOCK, ab, *sorted(rest)]
    c = np.array(
        [
            [
                int(d in graph.boundary[f]) - int(d[::-1] in graph.boundary[f])
                for d in cols
            ]
            for f in faces
        ]
    )
    a = np.diag([1 / graph.area[f] for f in faces])
    k, h = 18, 1 / 3
    u, w = np.eye(len(cols)), np.eye(len(faces))
    step = np.block([[u - h**2 * c.T @ a @ c, h * c.T @ a], [-h * c, w]])
    bracket = k * np.block([[0 * u, c.T], [-c, 0 * w]])
    hess = np.block([[2 * u, -h * c.T @ a], [-h * a @ c, 2 * a]]) / 108
    np.testing.assert_allclose(
        step[0] @ bracket[:, :3], [-9, 6, -3], atol=1e-14, rtol=0
    )
    np.testing.assert_allclose(
        bracket @ hess, (step - np.linalg.inv(step)) / 2, rtol=0, atol=1e-14
    )
    np.testing.assert_allclose(step.T @ hess @ step, hess, atol=1e-14, rtol=0)


def test_uncertainty_and_unmeasured_phase():
    data = qa.report()
    alt = qa.report(kappa=36)
    assert data["BC_rates"] == alt["BC_rates"]
    assert data["turn"] == alt["turn"]
    for name, rows in data["Q_means"].items():
        assert rows["remote"][1] == alt["Q_means"][name]["remote"][1]
    # Changing the pulse gain inversely hides the change of bracket.
    p, h, panel, ids = qa.qr.apparatus()
    e = qa.qr.sharp(h, panel, ids[1], False)
    q = tuple(data["Q"])
    np.testing.assert_allclose(
        qa.phase_reference(panel, ids, 1 / 6 + pi / 2),
        data["AB_hits"],
        atol=2e-14,
        rtol=0,
    )
    for u in (q, qa.qr.CLOCK, panel.edges[1]):
        assert qa.phase_probe(p.chart, e, u, q, 18, F(1, 6)) == qa.phase_probe(
            p.chart, e, u, q, 36, F(1, 12)
        )
    assert F(alt["decoded"]["field"]) == F(1, 216)
    eps = 1e-5
    for a, b, d, u, w in product((-eps, eps), repeat=5):
        rates = data["BC_rates"].copy()
        rates["AB"] += a
        hop, odd = rates["AC"]
        rates["AC"] = [hop + b, odd + d]
        result = qa.infer(rates, 1 / 9 + 2 * u, 1 + w, -1 - w)
        assert 0.99935 < result["Z"] < 1.00065
        left, right, held = data["AB_hits"]
        for da, db in product((-eps, eps), repeat=2):
            _, price = qa.same_link(
                (left + da, right + db, held), 1 / 18 + u / 4, -0.5 + w, 0.5 - w
            )
            assert 0.99935 < price / result["material"] < 1.00065
