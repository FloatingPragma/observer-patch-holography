"""Compare two repeated contacts of a supplied colour with an adjacent vacancy.

The proposed contact acts on six quiet input sectors of the native repair.
It uses a fixed quarter turn and the native electric swap. Preparation, timing
and readout belong to this comparison proposal. Flux is in units of e/3.
"""

from collections import defaultdict
from dataclasses import replace
from itertools import product
import json

import sympy as sp

from model.candidate_laws.reciprocal_seam.electric import CHARGE_THIRDS, repair_terms, swap_term
from model.experiments.joined_seam.replay import LOADS, PORT_CHARGES, VACANT


COLOURS = (1, 2, 3)
QUARTER_TURN = sp.sqrt(2) / 2


def colour_vacancy(left, right):
    return (left in COLOURS and right == VACANT) or (right in COLOURS and left == VACANT)


def proposed_contact(left, right, flux):
    native = repair_terms(left, right, flux)
    if not colour_vacancy(left, right):
        return native
    stay, = native
    hop = swap_term(left, right, flux)
    return (replace(stay, amplitude=QUARTER_TURN), replace(hop, amplitude=-sp.I * QUARTER_TURN))


def budgets(left, right, flux):
    return (LOADS[left] + LOADS[right], PORT_CHARGES[left] + PORT_CHARGES[right],
            CHARGE_THIRDS[left] + CHARGE_THIRDS[right],
            flux - CHARGE_THIRDS[left], -flux - CHARGE_THIRDS[right])


def norm_sq(value):
    return sp.simplify(value * sp.conjugate(value))


def contact_matrix(colour, initial_flux):
    """Build both columns from the proposal, with the flux of each occupied site."""
    first = (colour, VACANT, initial_flux)
    swap = swap_term(*first)
    basis = (first, (swap.left, swap.right, swap.flux))
    matrix = sp.zeros(2)
    for column, state in enumerate(basis):
        for term in proposed_contact(*state):
            row = basis.index((term.left, term.right, term.flux))
            matrix[row, column] += term.amplitude
    return basis, matrix


def colour_reference_read(columns, contacts):
    """Contract the transported source and a retained three-colour reference.

    A terminal Bell projection compares the right stock and the reference.
    The left stock and the link reading are traced over at the terminal cut.
    """
    joint = {}
    for reference, (basis, matrix) in columns.items():
        amplitudes = (matrix ** contacts)[:, 0] / sp.sqrt(len(COLOURS))
        for (left, right, flux), amplitude in zip(basis, amplitudes, strict=True):
            joint[reference, left, right, flux] = amplitude
    assert sum(norm_sq(amplitude) for amplitude in joint.values()) == 1
    arrivals = 0
    projected = defaultdict(int)
    for (reference, left, right, flux), amplitude in joint.items():
        if right in COLOURS:
            arrivals += norm_sq(amplitude)
        if right == reference:
            projected[left, flux] += amplitude / sp.sqrt(len(COLOURS))
    accepted = sum(norm_sq(amplitude) for amplitude in projected.values())
    return arrivals, accepted


def run():
    initial_flux = sp.Symbol("F", real=True)
    unchanged = 0
    for left, right in product(range(len(LOADS)), repeat=2):
        terms = proposed_contact(left, right, initial_flux)
        if not colour_vacancy(left, right):
            assert terms == repair_terms(left, right, initial_flux)
            unchanged += 1
        assert sum(norm_sq(term.amplitude) for term in terms) == 1
        for term in terms:
            assert budgets(term.left, term.right, term.flux) == budgets(left, right, initial_flux)
    assert unchanged == 43
    columns = {colour: contact_matrix(colour, initial_flux) for colour in COLOURS}
    swap = sp.Matrix([[0, 1], [1, 0]])
    for colour, (basis, matrix) in columns.items():
        assert basis == ((colour, VACANT, initial_flux), (VACANT, colour, initial_flux - 1))
        assert matrix == QUARTER_TURN * (sp.eye(2) - sp.I * swap)
        assert matrix.H * matrix == sp.eye(2)
        assert matrix ** 2 == -sp.I * swap

    # Independent classical stay/swap decisions give the same first-cut rate.
    incoherent = sp.diag(1, 0)
    readings = []
    for contacts, expected in ((1, sp.Rational(1, 2)), (2, 1)):
        incoherent = (incoherent + swap * incoherent * swap.H) / 2
        assert incoherent[1, 1] == sp.Rational(1, 2)
        arrivals, accepted = colour_reference_read(columns, contacts)
        assert arrivals == accepted == expected
        for colour in COLOURS:
            quiet, = repair_terms(colour, VACANT, initial_flux)
            assert (quiet.left, quiet.right, quiet.flux, quiet.amplitude) == (colour, VACANT, initial_flux, 1)
        readings.append({"contacts": contacts, "native_receiver_colour": "0",
                         "coherent_receiver_colour": str(arrivals),
                         "coherent_receiver_colour_reference_Bell_acceptance": str(accepted),
                         "incoherent_receiver_colour": str(incoherent[1, 1])})
    return {"native_columns_identical_off_proposed_sector": unchanged,
            "colour_vacancy_columns_changed": 6,
            "budgets_checked": ["total load", "total 6Y", "total electric charge",
                                "left and right Gauss residual for symbolic incoming flux F"],
            "initial_labels": ["colour", "vacancy", "F"],
            "arrival_labels": ["vacancy", "original colour", "F-1"],
            "two_contact_amplitude_relative_to_unit_swap": "-i",
            "measurements": readings}


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
