"""Rebuild joint words and audit the instantaneous and late current detectors."""

import numpy as np
import pytest
from sympy import Rational

from model.candidate_laws.reciprocal_seam.electric import swap_term
from model.candidate_laws.reciprocal_seam.openwave.row_02.catalogue_balance.lines import readings


@pytest.mark.parametrize('load', (0, 8))
def test_line_detector(load):
    # The charge and both field readings move coherently. Verify closure, including
    # the decorated outer transposition. Every basis vector has one lower.
    states = [((5, 0, 0), (0, 0)), ((0, 5, 0), (3, 0)), ((0, 0, 5), (3, 3))]
    operators = []
    h = np.zeros((3, 3))
    for link in (0, 1):
        swap = np.zeros_like(h)
        for k, (word, field) in enumerate(states):
            a, b = word[link:link+2]
            t = swap_term(a, b, field[link])
            updated = list(field)
            updated[link] = t.flux
            result = word[:link]+(t.left, t.right)+word[link+2:]
            swap[states.index((result, tuple(updated))), k] = 1
            h[k, k] += field[link]**2/36 + load*(int(a != b))
        h += (np.eye(3)-swap)/2
        operators.append(swap)
    s, t = operators
    assert np.array_equal(t@s@t, np.eye(3)[::-1])
    energy, vectors = np.linalg.eigh(h)
    x = np.diag([-1., 0., 1.])
    current = 1j*(h@x-x@h)
    spectral = vectors.T @ current @ vectors
    assert np.max(np.abs(spectral.diagonal())) < 1e-14
    assert np.linalg.norm(current @ h - h @ current) > .5
    data = readings(load)
    for k, row in enumerate(data):
        u = vectors[:, k]
        direct = dict(energy=energy[k], launch=u[0]**2, middle=u[1]**2,
                      odd=(u[0]-u[2])**2/2, squared=np.linalg.norm(spectral[:, k])**2)
        for key, (a, b) in row.items():
            assert 0 < a <= b < a+Rational(1, 10**12)
            assert abs(float(a)-direct[key]) < 1e-12
        assert row['launch'][0] > Rational(3, 1000)
        # A charge localized at B or odd across the ends is counted only once.
        assert abs(direct['squared']-(direct['middle']+direct['odd'])/2) < 1e-13
    if load:
        # A three-parameter shell fits all three squared-current means, despite
        # zero conserved velocity. No line is held out for this diagnostic.
        shift = Rational('-3.8647320746')
        speed2 = Rational('0.5330161509')
        rest = Rational('3.5137525419')
        for row in data:
            for e in row['energy']:
                assert e+shift > rest
                prediction = speed2*(1-(rest/(e+shift))**2)
                for value in row['squared']:
                    assert abs(value-prediction) < Rational(1, 10**8)
        assert data[1]['squared'][1] < data[2]['squared'][0]
    else:
        assert data[2]['energy'][0]-data[1]['energy'][1] > Rational(9676, 10000)
        assert data[1]['squared'][0]-data[2]['squared'][1] > Rational(1526, 10000)
    for time in (1, 7, 19):
        u = (vectors*np.exp(-1j*energy*time)) @ vectors.T
        mean = (u.conj().T @ x @ u - x)/time
        assert np.linalg.norm(mean, 2) <= 2/time+1e-14
