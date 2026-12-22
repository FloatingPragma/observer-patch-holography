"""Verify native guard echoes and their independent amount and phase records."""

import argparse
from hashlib import sha256
from itertools import product
import json
from math import pi
from pathlib import Path

import numpy as np
from scipy.linalg import expm

from model.candidate_laws.contrast_memory_spherical_v1 import law
from model.executable_model.carrier import federation

from .. import experiment, schedule


HERE = Path(__file__).resolve().parent
WORDS = tuple(product((0, 2), repeat=2))
WORD_IDS = [law.SRC.index(word) for word in WORDS]
CONTRAST = 8
DIFFERENCE = np.array([a != b for a, b in WORDS], dtype=int)
UNLIKE_COST = 32.5
TOLERANCE = 3e-11


def private(degree, load):
    return (6 - degree) * CONTRAST * load**2


def blank(degrees):
    term = law.seam_term(CONTRAST)
    exchange, contrast = law.local_term_parts()
    full = exchange + CONTRAST * contrast
    native = term[np.ix_(WORD_IDS, WORD_IDS)]
    np.testing.assert_allclose(native, full[np.ix_(WORD_IDS, WORD_IDS)], atol=TOLERANCE, rtol=0)
    np.testing.assert_allclose(
        full[WORD_IDS, :][:, np.delete(np.arange(law.DIM), WORD_IDS)], 0,
        atol=TOLERANCE, rtol=0,
    )
    bare = native + np.diag([sum(private(d, n) for d, n in zip(degrees, word)) for word in WORDS])
    assert native[1, 1] == UNLIKE_COST and native[1, 2] == -0.5
    return bare


def link_phases(dwell):
    # The two same-address return amplitudes have a common generator phase.
    # Their ratio is the conditional two-reference phase calibration.
    pulse = expm(-0.5j * dwell * blank((5, 6)))
    ratio = pulse[1, 1] / pulse[2, 2]
    np.testing.assert_allclose(abs(ratio), 1, atol=TOLERANCE, rtol=0)
    phase_wait = (-np.angle(-ratio) % (2 * pi)) / private(5, 2)
    shared = ratio * np.exp(-0.5j * dwell * private(5, 2))
    return float(phase_wait), shared


def private_wait(degrees, t):
    diagonal = np.array([1.0 + 0j])
    for degree in degrees:
        diagonal = np.kron(diagonal, (1, np.exp(-1j * private(degree, 2) * t)))
    return diagonal


def native_layer(degrees, parity, t):
    operator = np.array([[1.0 + 0j]])
    if parity:
        operator = np.diag(private_wait(degrees[:1], t))
    for i in range(parity, len(degrees) - 1, 2):
        operator = np.kron(operator, expm(-1j * t * blank(degrees[i:i+2])))
    if parity:
        operator = np.kron(operator, np.diag(private_wait(degrees[-1:], t)))
    return operator


def guard_piece(degrees, dwell, phase_strength=1.0):
    elapsed, g = link_phases(dwell)
    half = native_layer(degrees, 1, dwell / 2)
    phase = private_wait(degrees, elapsed * phase_strength)
    action = phase[:, None] * half
    echo = action @ action
    return echo, elapsed, g


def intended_piece(degrees, dwell, g):
    # An unused degree-five rail has the double's g². A used rail has g.
    word = np.array(list(product((0, 1), repeat=len(degrees))))
    wall = (word[:, 1:-1:2] != word[:, 2::2]).sum(axis=1)
    doubles = word[:, 1:-1].sum(axis=1)
    ends = (word[:, [0, -1]] * (2 * (np.array(degrees)[[0, -1]] == 5))).sum(axis=1)
    return np.exp(-1j * UNLIKE_COST * dwell * wall) * g**(doubles + ends)


def inventory(degrees):
    words = np.array(list(product((0, 1), repeat=len(degrees))))
    admitted = (words[:, ::2] != words[:, 1::2]).all(axis=1)
    return admitted, words


def stock_read(operator, flags):
    # Columns are distinct sharp launches. The rejected rows are all
    # occupations in which at least one dimer's total has changed.
    leakage = abs(operator[np.ix_(~flags, flags)])**2
    return leakage.sum(axis=0)


def certify_route():
    board = federation(2)
    _, path, _ = experiment.guide(board)
    ports = tuple(path[1:-1])
    assert len(ports) % 2 == 0 and len(set(ports)) == len(ports)
    assert all(b in board.neighbours[a] for a,b in zip(path[:-1], path[1:], strict=True))
    degrees = tuple(int(board.degree[i]) for i in ports)
    assert all(a == b for a,b in zip(degrees[::2], degrees[1::2], strict=True))
    assert all({a, b} == {5, 6} for a,b in zip(degrees[1:-1:2], degrees[2::2], strict=True))
    return ports, degrees


def check_panel(degrees, intra, inter):
    flags, words = inventory(degrees)
    piece, elapsed, g = guard_piece(degrees, inter / 2)
    np.testing.assert_allclose(piece, np.diag(intended_piece(degrees, inter / 2, g)), atol=TOLERANCE, rtol=0)
    swap = native_layer(degrees, 0, pi)
    echo = swap @ piece @ swap @ piece
    wrong_piece, _, _ = guard_piece(degrees, inter / 2, phase_strength=0.5)
    wrong = swap @ wrong_piece @ swap @ wrong_piece
    passive = native_layer(degrees, 1, inter)
    right = native_layer(degrees, 0, intra)
    labels = words[flags]
    unlike = (labels[:, 1:-1:2] != labels[:, 2::2]).sum(axis=1)
    ideal = np.exp(-1j * UNLIKE_COST * inter * unlike)
    kept = echo[np.ix_(flags, flags)]
    # Two full material reversals leave no orientation-dependent end phase.
    reference = kept[0, 0] / ideal[0]
    np.testing.assert_allclose(kept, reference * np.diag(ideal), atol=TOLERANCE, rtol=0)
    np.testing.assert_allclose(abs(reference), 1, atol=TOLERANCE, rtol=0)
    for operator in (echo, wrong, passive):
        np.testing.assert_allclose((abs(operator[:, flags])**2).sum(axis=0), 1, atol=TOLERANCE, rtol=0)
    echo_stock = stock_read(echo, flags)
    wrong_stock = stock_read(wrong, flags)
    passive_stock = stock_read(passive, flags)
    assert max(echo_stock) < TOLERANCE**2 and max(wrong_stock) > 1e-7 and max(passive_stock) > 1e-7
    # Read a held quarter-orientation launch. Retain all sharp addresses
    # at the terminal appointment, including wrong amount words.
    select = np.flatnonzero(flags)[0]
    initial = right[:, select]
    phase_response = echo @ initial
    expected = reference * ideal * initial[flags]
    np.testing.assert_allclose(phase_response[flags], expected, atol=TOLERANCE, rtol=0)
    return {
        "degrees": degrees,
        "guide_stock_words": len(flags),
        "original_amount_two_words": int(sum(flags)),
        "exchange_clock_period": intra + inter + 4 * elapsed + 2 * pi,
        "private_phase_wait": elapsed,
        "coherent_return_relative_to_held_same_launch": [
            float(np.vdot(initial, phase_response).real), float(np.vdot(initial, phase_response).imag),
        ],
        "dimer_amount_change_by_sharp_input": {
            "native_echo": echo_stock.tolist(),
            "same_calendar_half_phase": wrong_stock.tolist(),
            "passive_link": passive_stock.tolist(),
        },
        "max_logical_operator_discrepancy": float(np.max(abs(phase_response[flags] - expected))),
    }


def run():
    ports, degrees = certify_route()
    delta = schedule.DELTA
    ordering, exchange = experiment.couplings(CONTRAST)
    np.testing.assert_allclose((ordering, exchange), (16.25, 0.5), atol=TOLERANCE, rtol=0)
    ratio = 2 / 65
    panels = []
    for multiplier in (0.5, 1, 2):
        for n in (2, 3, 4):
            panel = check_panel(degrees[:2*n], delta, multiplier * ratio * delta)
            panel.update(dimers=n, link_duty_relative_to_electric=multiplier)
            panels.append(panel)
    return {
        "protocol_sha256": sha256((HERE / "PROTOCOL.md").read_bytes()).hexdigest(),
        "full_electric_route_internal_addresses": ports,
        "full_electric_route_degrees": degrees,
        "binary_loads": [0, 2],
        "degree_private_cost": private(5, 2),
        "native_unlike_ordering_cost": UNLIKE_COST,
        "original_exchange_clock_intradimer_dwell": delta,
        "original_calibrated_link_ratio": ratio,
        "panels": panels,
    }


def compare(saved, fresh):
    if isinstance(fresh, dict):
        assert fresh.keys() == saved.keys()
        for key, val in fresh.items():
            compare(saved[key], val)
    elif isinstance(fresh, (tuple, list)):
        for want, actual in zip(saved, fresh, strict=True):
            compare(want, actual)
    elif isinstance(fresh, float):
        np.testing.assert_allclose(fresh, saved, atol=TOLERANCE, rtol=0)
    else:
        assert fresh == saved


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true", help="Create the exploratory receipt")
    args = parser.parse_args()
    p = HERE / "receipt.json"
    actual = run()
    if args.write:
        with p.open("x") as f:
            f.write(json.dumps(actual, indent=2, allow_nan=False) + "\n")
    else:
        compare(json.loads(p.read_bytes()), actual)
    print("Native pulse guard: full word operators and changed-phase controls verified.")


if __name__ == "__main__":
    main()
