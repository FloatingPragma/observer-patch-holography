"""Replay the source matching experiment and check the isolated path reader analytically."""

import cmath
from collections import deque
from fractions import Fraction as Q
from math import cos, exp, pi

import numpy as np
from scipy.linalg import expm

from model.candidate_laws.reciprocal_seam.openwave.receipts import matches
from model.candidate_laws.reciprocal_seam.openwave.row_26.material_equivalence import relocation


def test_matched_source_readings():
    result = relocation.experiment()
    assert matches(relocation.RECEIPT, result)
    native = result["panels_by_load_gain"]["8"]
    control = result["panels_by_load_gain"]["0"]
    for panel in (native, control):
        baseline, shared, private = map(Q, panel["mounted_energies"])
        assert Q(panel["private_switch_weight"]) * (private - baseline) == shared - baseline
    contrasts = native["contrasts_to_ordinary"]
    for tag in ("0", "4"):
        assert contrasts["shared"]["full_jet_in_vacancy_and_single_preparations"][tag][1] == "9/2"
        jet = contrasts["matched_private"]["full_jet_in_vacancy_and_single_preparations"][tag]
        assert jet[:3] == ["0", "0", "0"]
    intervals = contrasts["matched_private"]["full_contrast_in_1e_minus_18"]
    assert intervals["0"][0] > 0 > intervals["4"][1]
    shared = Q(contrasts["shared"]["three_bond_vacancy_contrast"][2])
    private = Q(contrasts["matched_private"]["three_bond_vacancy_contrast"][2])
    assert shared > Q(4, 1000) and private < -Q(4, 1000)
    assert 2 * exp(-2 * 10**6 * (0.004 / 2)**2) < 0.001
    assert Q(control["contrasts_to_ordinary"]["matched_private"]["three_bond_vacancy_contrast"][2]) > 0


def test_path_reader_against_free_single_vacancy_propagation():
    # At zero load cost, one vacancy on four neutral sites evolves under half
    # the path Laplacian. Its endpoint propagator has this cosine expansion.
    for exposure in relocation.EXPOSURES:
        amplitude = 0.25 + 0j
        for k in range(1, 4):
            angle = pi * k / 4
            amplitude += (0.5 * cos(angle / 2) * cos(3.5 * angle)
                          * cmath.exp(-1j * float(exposure) * (1 - cos(angle))))
        bounds = relocation.path_spectrometer((0, 4, 4, 4), 0, exposure)
        assert abs(float(bounds[0]) - abs(amplitude)**2) < 1e-14


def test_charged_path_against_dressed_swaps():
    stocks = (0, 5, 4, 0)
    initial = (stocks, (0, 0, 0))
    states = {initial: 0}
    frontier = deque([initial])
    transitions = []
    while frontier:
        word, flux = state = frontier.popleft()
        diagonal = 0
        for i in range(3):
            term = relocation.swap_term(word[i], word[i + 1], flux[i])
            out_word, out_flux = list(word), list(flux)
            out_word[i:i + 2] = term.left, term.right
            out_flux[i] = term.flux
            other = tuple(out_word), tuple(out_flux)
            if other not in states:
                # On this tree every stock word fixes its three fluxes.
                assert len(states) < 12
                states[other] = len(states)
                frontier.append(other)
            transitions.append((states[other], states[state], -0.5))
            diagonal += 0.5 + 8 * (relocation.load(word[i]) - relocation.load(word[i + 1]))**2
        transitions.append((states[state], states[state], diagonal))
    assert len({word for word, _ in states}) == len(states) == 12
    generator = np.zeros((12, 12))
    for row, col, coefficient in transitions:
        generator[row, col] += coefficient
    release = expm(-2j * generator)[:, states[initial]]
    mouth_probability = sum(abs(release[index])**2 for (word, _), index in states.items() if word[-1] == 0)
    bounds = relocation.path_spectrometer(stocks, 8, Q(2))
    assert abs(float(bounds[0]) - mouth_probability) < 1e-14
