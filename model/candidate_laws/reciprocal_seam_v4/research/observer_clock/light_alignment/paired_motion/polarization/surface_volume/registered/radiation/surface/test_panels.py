"""Check both disjoint current estimates and their exact worst-case alternatives."""

from fractions import Fraction as F

import numpy as np
import pytest
import sympy as sy

from . import certificate, live, panels, plate


@pytest.fixture(scope="module")
def bank():
    return panels.setup()


def test_expanded_dipole(bank):
    patch, _, _, _ = bank
    assert (len(patch.points), len(patch.status), sum(patch.status.values())) == (650, 1831, 1609)
    assert (len(patch.faces), sum(map(len, patch.faces))) == (329, 531)
    rows = certificate.bounds(plate.extend(patch, 64, periodic=False), 64)
    for row, floor in zip(rows.values(), (38, 21, 60), strict=True):
        margin = -row["centre"]-F(floor, 100)
        assert margin > 0 and row["radius2"] < margin**2


def test_native_panel_and_two_continuations(bank):
    patch, design, kicks, taps = bank
    responses = []
    for layered in (False, True):
        table, response = panels.propagate(patch, kicks, taps, layered)
        assert np.max(abs(table-np.array(design, float))) < 1e-12
        responses.append(response)
    assert all(responses[0][key]-responses[1][key] > .009 for key in responses[0])


def test_exposure_tie_and_signed_currents(bank):
    _, design, kicks, _ = bank
    assert kicks[1] == panels.q_snapshot.AB
    coeff = list(panels.readers(design))
    for k, (support, (gain, weights, witness)) in enumerate(coeff):
        assert abs(float(gain)-(106.693189, 1599.779572, 75.803837)[k]) < 1e-6
        matrix = design[36*k:36*k+36, :] if k < 2 else design
        assert witness[27]*4 == gain and max(map(abs, matrix*witness)) == 1
        for label, width, (n, t) in live.profiles():
            n, t = sy.Rational(str(n)), sy.Rational(str(t))
            pulses = sy.Matrix([(i-9)**2-14 for i in range(27)])
            field = matrix[:, :27]*pulses + n*matrix[:, 27]/4 - matrix[:, 28]/7
            shifted = field+(t-n)*matrix[:, 1]/54
            assert weights.dot(shifted[list(support), :]) == n
            # Transfer an arbitrary amount of dwell into the unreported first pilot.
            delta = t/5
            assert shifted == field-delta*matrix[:, 1]/54+(t+delta-n)*matrix[:, 1]/54
            tied = abs(n) <= gain*sy.Rational(5, 10**9)
            assert bool(tied) == (k == 1 and label == "BC" and width == 30)
