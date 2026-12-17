"""An exact nuisance space, a detectable dispersive price and calibrated error."""

import json
from math import pi, sqrt

import numpy as np
from flint import arb, ctx

from . import site_free as m


def test_native():
    row = m.report()
    saved = json.loads(m.OUT.read_bytes())
    for k, v in row.items():
        if k == "manifest":
            assert v == saved[k]
        elif k in ("inputs", "held"):
            for key, value in v.items():
                np.testing.assert_allclose(value, saved[k][key], rtol=0, atol=2e-11)
        else:
            np.testing.assert_allclose(v, saved[k], rtol=0, atol=2e-11)
    assert sum(p > 0.653 for p in row["sign_check"]) == 1
    assert row["inputs"]["later"] > 0.696
    held = row["held"]
    assert abs(held["forecast"] - held["direct"]) < 1e-11
    assert held["direct"] - held["copy"] > 0.18
    np.testing.assert_allclose(
        row["invariants"], [0, 1 / (27 * pi)], rtol=0, atol=1e-12
    )


def test_full_nuisance_and_nonzero_colours():
    d = np.diff(np.eye(4, dtype=int), axis=0)
    # For every pair, D^T E = - (parked + internal charges).
    b = np.array([[int(i in pair) for i in range(4)] for pair in m.PAIRS])
    e = np.array([m.flux(pair) for pair in m.PAIRS])
    np.testing.assert_array_equal(e @ d, 3 * b - np.array(m.PARKED))
    gram = d @ d.T
    np.testing.assert_array_equal(m.interaction(np.diag(e @ gram @ e.T)), [0, 0])
    np.testing.assert_array_equal(
        m.interaction(np.diag(e @ gram @ gram @ e.T)), [1, -2]
    )
    for weight in np.eye(4, dtype=int):
        alias = d @ np.diag(weight) @ d.T
        absorbed = (9 - 6 * np.array(m.PARKED)) * weight
        dif = np.diag(e @ alias @ e.T) - b @ absorbed
        assert np.all(dif == dif[0])
    # Every cut contrast survives arbitrary local prices at this exterior.
    for prices in b.T:
        np.testing.assert_array_equal(m.interaction(prices), [0, 0])
    assert round(np.linalg.det(b.T @ b)) == 48


def test_pole():
    # Rival U adds an independently chosen site price plus a positive pole.
    d = np.diff(np.eye(4), axis=0)
    gram = d @ d.T
    kernel = np.eye(3) / (27 * pi) + 0.01 * gram @ np.linalg.inv(2 * np.eye(3) + gram)
    u = np.array(
        [
            m.flux(pair) @ kernel @ m.flux(pair)
            + sum((0.012, -0.015, 0.086, 0.02)[i] for i in pair)
            for pair in m.PAIRS
        ]
    )
    gate = m.turn(pi / 4, u)
    signed = []
    for y in (2, 3):
        # Rows at home 0 are final after its first link in a list.
        p = m.probability(gate, (1, y), 0, 1)
        a = m.probability(gate, (1, y), 0, 1, strict=True)
        signed.append((a - 0.5) / p)
    assert abs((signed[0] - signed[1]) / 9 + 0.02 / 56) < 1e-13
    assert abs(m.interaction(u)[0] + 0.02 / 56) < 1e-13


def test_bounds():
    rates = m.inputs()
    p, a = rates["end"][0]
    assert (
        min(
            *rates["centre"],
            p,
            rates["end"][1][0],
            rates["joint"] / (1 - rates["end"][1][0]),
        )
        > 0.49969
    )
    with ctx.workprec(128):
        eps = arb("1e-7")
        u = (arb(a) - 0.5) / p
        assert abs(u) < 0.01769 and (1 + abs(u)) * eps / (p - eps) < arb("2.1e-7")
        perturbed = (1 + (u + arb(0, "2.1e-7")) ** 2).sqrt()
        g = ((arb(p, "1e-7")).sqrt() * perturbed).asin() / perturbed
        assert abs(g - arb.pi() / 4) < 2 * eps
        assert (1 + arb(".5")) * eps / (arb(".5") - eps) < arb("3.1e-7")
        for t, coef, bound in ((".05305", "3", ".00003"), (".01768", "5.1", ".00015")):
            assert arb(t) - (arb(t) ** 2 - arb(coef) * eps / arb(".098")).sqrt() < arb(
                bound
            )
        du = 2 * (arb(".00003") + arb(".00015") + arb("2.1e-7"))
        assert 12 * (arb(".786") * du + 2 * eps * arb("1.18")) + eps < arb(".0035")
    assert 2 * sqrt(2) * (4 + sqrt(2)) * 4.7e-8 < 7.2e-7
