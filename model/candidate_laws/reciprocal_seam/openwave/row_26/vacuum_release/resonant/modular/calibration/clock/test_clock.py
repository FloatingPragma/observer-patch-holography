"""Checks from independent parity, sign-class, and spectral calculations."""

from itertools import combinations, product
import json
from math import isclose, log, pi

import numpy as np
from scipy.linalg import expm

from model.candidate_laws.reciprocal_seam.openwave.row_26.vacuum_release.resonant.modular.calibration.clock import (
    measure as m,
)


def test_all_local_cuts():
    colours = (1, 2, 3)
    winners = set()
    for count in range(6):
        for group in combinations((0, *colours, 5), count):

            def crossing(a, b):
                return (a in group) != (b in group)

            rates = [sum(crossing(a, b) for a, b in combinations(colours, 2))]
            rates += [sum(crossing(k, c) for c in colours) for k in (0, 5)]
            if rates[0] and len(set(rates)) == 1:
                winners.add(frozenset(group))
    labels = {0, 1, 2, 3, 5}
    assert winners == {
        frozenset(g) for c in colours for g in ({0, 5, c}, labels - {0, 5, c})
    }


def test_clock_factor_and_complete_contacts():
    _, _, f, P, rho = m.setup()
    observed = m.contacts(rho, f, m.CUTS["balanced"])
    a, r, beta, work, score = m.decode(observed)
    parity = np.einsum("eij,nji->ne", P, rho)
    np.testing.assert_allclose(a, 2 / 3, rtol=0, atol=1e-14)
    np.testing.assert_allclose((1 - r / a) / 2, parity, rtol=0, atol=1e-14)
    np.testing.assert_allclose(beta, log(1.5), rtol=0, atol=1e-14)
    prior = json.loads((m.HERE.parent / "readings.json").read_bytes())["readings"]
    for i, key in enumerate(m.NAMES[1:], 1):
        assert abs(work[i] - prior[key]["work"]) < 1e-11
        assert abs(score[i] - prior[key]["entropy_slope"]) < 1e-11
    for edge in range(5):
        reduced = np.zeros((len(rho), 2, 2), complex)
        total = np.zeros(len(rho))
        for labels, block in m.blocks(edge, rho, f):
            total += np.trace(block, axis1=1, axis2=2).real
            p, q = [k in m.CUTS["balanced"] for k in labels]
            if p != q:
                reduced += block if p else block[:, ::-1, ::-1]
        np.testing.assert_allclose(total, 1, rtol=0, atol=1e-14)
        reduced /= 2 / 3
        reference = reduced[0]
        h = (m.EYE - m.S) / 2
        thermal = expm(-beta[edge] * h)
        np.testing.assert_allclose(
            reference, thermal / thermal.trace(), atol=1e-14, rtol=0
        )
        # Finite KMS identity on matrix units for A(iβ) = e^-βH A e^βH.
        for x, y in product(np.eye(4).reshape(4, 2, 2), repeat=2):
            left = np.trace(reference @ x @ y)
            right = np.trace(reference @ y @ thermal @ x @ np.linalg.inv(thermal))
            assert abs(left - right) < 1e-14
        np.testing.assert_allclose(
            np.trace(reduced @ h, axis1=1, axis2=2), parity[:, edge], atol=1e-14, rtol=0
        )


def test_unbalanced_control_and_diamond_requirements():
    record = m.survey()
    assert m.rounded(record) == json.loads((m.HERE / "readings.json").read_text())
    clocks = record["clocks"]
    alt = clocks["lower_reversed"]
    assert isclose(alt["beta"], log(5 / 3))
    assert alt["bounds"]["work"][2][0] > 0.0027
    assert abs(clocks["charge_only"]["beta"]) < 1e-14
    assert clocks["balanced"]["bounds"]["work"][2][1] < 0.000019
    case = record["conditional_diamond"]
    assert isclose(pi * case["central_exposure"], log(1.5))
    assert isclose(pi * case["uniform_exposure"] * 2 / 5, log(1.5))
    assert pi * 0.01 < log(1.5)
    assert case["measured_proper_weight"] is None
