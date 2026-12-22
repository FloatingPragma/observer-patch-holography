"""Exact Lie and readout ranks for protected Interval Echo seam dwells."""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np

from model.candidate_laws.contrast_memory_spherical_v1.law import SRC, seam_term
from model.candidate_laws.interval_echo.candidate import KAPPA
from model.executable_model import cell


PRIME = 97
ROOT = 19  # Image of exp(i pi/16) in F_97.
AB, AC, BC = (0, 1), (0, 2), (1, 2)
EFFECTS = (
    ((), 0),
    ((), 1),
    ((), 2),
    (((AB, 8),), 0),
    (((AC, 8),), 0),
    (((BC, 8),), 1),
    (((AB, 8), (AC, 8)), 0),
    (((AB, 1), (AC, 8)), 0),
    (((AC, 8), (AB, 8)), 0),
)


def determinant_mod(rows):
    matrix = np.array(rows, dtype=np.int64) % PRIME
    result = 1
    for col in range(len(matrix)):
        pivots = np.flatnonzero(matrix[col:, col])
        if not len(pivots):
            return 0
        pivot = col + int(pivots[0])
        if pivot != col:
            matrix[[col, pivot]] = matrix[[pivot, col]]
            result = -result
        value = int(matrix[col, col])
        result = result * value % PRIME
        row = matrix[col] * pow(value, -1, PRIME) % PRIME
        lower = matrix[col + 1:]
        lower[:] = (lower - lower[:, col, None] * row) % PRIME
    return result


def triangle_generators():
    active = [SRC.index((1, 0)), SRC.index((0, 1))]
    twice_reduced = 2 * seam_term(KAPPA)
    block = twice_reduced[np.ix_(active, active)]
    if not np.array_equal(block, [[17, -1], [-1, 17]]):
        raise ArithmeticError("changed registered blank one-load contact")
    imaginary = pow(ROOT, 8, PRIME)
    generators = []
    for pair in (AB, AC, BC):
        generator = np.zeros((3, 3), dtype=np.int64)
        generator[np.ix_(pair, pair)] = -imaginary * block.astype(np.int64)
        generators.append(generator % PRIME)
    return generators


def bracket(left, right):
    return (left @ right - right @ left) % PRIME


def lie_determinant():
    a, b, c = triangle_generators()
    ba, ca, cb = bracket(b, a), bracket(c, a), bracket(c, b)
    operators = (a, b, c, ba, ca, cb, bracket(a, ba), bracket(b, ba), bracket(a, ca))
    return determinant_mod([operator.ravel() for operator in operators])


def pulse_mod(pair, units):
    """Reduce the addressed propagator at units * pi/16 in the cyclotomic ring."""
    a, b = pair
    half = pow(2, -1, PRIME)
    phase = pow(ROOT, -8 * units, PRIME)
    exchange = pow(ROOT, -units, PRIME)
    matrix = np.eye(3, dtype=np.int64)
    matrix[a, a] = matrix[b, b] = phase * (1 + exchange) * half % PRIME
    matrix[a, b] = matrix[b, a] = phase * (1 - exchange) * half % PRIME
    return matrix


def effect_determinant():
    identity = np.eye(3, dtype=np.int64)
    rows = []
    for steps, address in EFFECTS:
        word = identity.copy()
        inverse = identity.copy()
        for pair, units in steps:
            word = pulse_mod(pair, units) @ word % PRIME
            inverse = inverse @ pulse_mod(pair, -units) % PRIME
        if not np.array_equal(inverse @ word % PRIME, identity):
            raise ArithmeticError("word and reverse pulse disagree")
        effect = np.outer(inverse[:, address], word[address, :]) % PRIME
        rows.append(effect.ravel())
    return determinant_mod(rows)


def interference(wait, middle_coupling):
    """Complete terminal address table for the preparation, hold and reverse."""
    state = np.array([1, 0, 0], dtype=complex)
    steps = ((AB, np.pi / 2, KAPPA), (AC, wait, middle_coupling), (AB, 3 * np.pi / 2, KAPPA))
    for pair, duration, coupling in steps:
        eigenphase = np.exp(-1j * duration)
        phase = np.exp(-1j * coupling * duration)
        stay = phase * (1 + eigenphase) / 2
        move = phase * (1 - eigenphase) / 2
        state[list(pair)] = np.array([[stay, move], [move, stay]]) @ state[list(pair)]
    probability = np.abs(state) ** 2
    expected_difference = (np.cos(middle_coupling * wait) + np.cos((middle_coupling + 1) * wait)) / 2
    expected_third_address = (1 - np.cos(wait)) / 4
    if not np.allclose(
        [sum(probability), probability[0] - probability[1], probability[2]],
        [1, expected_difference, expected_third_address],
        rtol=0,
        atol=1e-14,
    ):
        raise ArithmeticError("independent terminal probability formulas disagree")
    return [round(float(value), 12) for value in probability]


def certificate():
    carrier = cell()
    visited = {0}
    frontier = [0]
    while frontier:
        for neighbour in carrier.neighbours[frontier.pop()]:
            if neighbour not in visited:
                visited.add(neighbour)
                frontier.append(neighbour)
    triangle = carrier.faces()[0]
    if len(visited) != carrier.n or len(triangle) != 3:
        raise ArithmeticError("a connected cell with a physical triangle is required")
    if pow(ROOT, 16, PRIME) != PRIME - 1:
        raise ArithmeticError("invalid image of the cyclotomic generator")
    for pair in (AB, AC, BC):
        swap = np.eye(3, dtype=np.int64)
        swap[list(pair)] = swap[list(reversed(pair))]
        if not np.array_equal(pulse_mod(pair, 16), swap):
            raise ArithmeticError("a native pi dwell no longer implements a swap")
    lie = lie_determinant()
    readouts = effect_determinant()
    if lie == 0 or readouts == 0:
        raise ArithmeticError("a triangle rank certificate failed")
    return {
        "preparation": "one load on one cell, all seam memories blank",
        "seam_dwell": "address one contact while other contacts and references are parked",
        "triangle_addresses": triangle,
        "finite_field_prime": PRIME,
        "image_of_exp_i_pi_over_16": ROOT,
        "triangle_lie_determinant_mod_prime": lie,
        "triangle_effect_determinant_mod_prime": readouts,
        "one_cell_unitary_lie_dimension": carrier.n ** 2,
        "one_cell_reversible_response_dimension": carrier.n ** 2 - 1,
        "one_cell_address_effect_span_dimension": carrier.n ** 2,
        "interference_at_t_pi_over_16": {
            "active_addresses_in_order": triangle,
            "native": interference(np.pi / 16, KAPPA),
            "idle_middle_contact": interference(0, KAPPA),
            "exchange_only_control": interference(np.pi / 16, 0),
            "other_nine_addresses_each": 0,
        },
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true", help="compare with the frozen receipt")
    arguments = parser.parse_args()
    text = json.dumps(certificate(), indent=2) + "\n"
    if arguments.check:
        if Path(__file__).with_name("receipt.json").read_text() != text:
            raise SystemExit("addressed one-cell certificate differs from its receipt")
    else:
        print(text, end="")


if __name__ == "__main__":
    main()
