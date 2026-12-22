"""Compare a charge-open outlet with the original Row 24 fork preparation."""

import argparse
from fractions import Fraction
from itertools import combinations, product
import json
from pathlib import Path

import numpy as np
from scipy.linalg import eigh

from ...row_24_decay.fork import material as fork
from ..passive_decay.material import columns


RECEIPT = Path(__file__).with_name("receipt.json")
WAITS = (0, 1, 2, 4, 8, 16, 32, 64, 128)
OUTCOMES = ("deficit", "balanced even", "balanced odd", "excess")


def outlet(board, dimers, heads):
    """Use the first physical relay into a third owner with equal-degree tips."""
    active = set(sum(dimers, ()))
    owners = {port // 12 for port in active}
    candidates = (
        (arm, rail, entry, exit_port, left, right)
        for arm in (1, 2)
        for rail in dimers[arm]
        for entry in board.neighbours[rail]
        if entry not in active and fork.edge(rail, entry) not in heads
        for exit_port in board.neighbours[entry]
        if exit_port // 12 not in owners and exit_port // 12 != entry // 12
        for left, right in fork.triangle(board, exit_port)
    )
    result = tuple(map(int, min(candidates)))
    assert result == (1, 0, 10, 20, 13, 19)
    return result


def binary_words(sites, source, spectator, receiver):
    # The old source and spectator dimers each hold one load. The one
    # continuous charge-open component holds four loads on six active ports.
    return np.array(
        [
            [int(port in (source[1 - a], spectator[1 - b], *occupied))
             for port in sites]
            for a, b, occupied in product((0, 1), (0, 1), combinations(receiver, 4))
        ],
        dtype=np.int64,
    )


def twice_generator(board, sites, words, heads, blanks):
    """Use the exact binary blank term and the stationary written terms."""
    slot = {port: index for index, port in enumerate(sites)}
    rows = {tuple(word): index for index, word in enumerate(words)}
    stock = np.ones((len(words), board.n), dtype=np.int64)
    stock[:, sites] = words
    energy = (16 * words) @ np.array([6 - board.degree[p] for p in sites])
    for (left, right), cost in heads.items():
        energy += 2 * cost * (1 - stock[:, left] * stock[:, right])
    twice = np.diag(energy)
    for left, right in blanks:
        i, j = slot[left], slot[right]
        for index in np.flatnonzero(words[:, i] != words[:, j]):
            changed = words[index].copy()
            changed[i], changed[j] = changed[j], changed[i]
            twice[index, index] += 17
            twice[rows[tuple(changed)], index] -= 1
    np.testing.assert_array_equal(twice, twice.T)
    return twice


def cold_bound(twice, intended):
    fixed = twice[np.ix_(intended, intended)]
    mixed = twice[np.ix_(~intended, intended)]
    trial = int(min(twice.diagonal()))
    lower = int(min(2 * fixed.diagonal() - abs(fixed).sum(axis=1)))
    norm_sq = int(max(abs(mixed).sum(axis=1)) * max(abs(mixed).sum(axis=0)))
    assert (trial, lower, norm_sq) == (361, 434, 2)
    bound = Fraction(norm_sq, (lower - trial) ** 2 + norm_sq)
    return {
        "twice_minimum_trial_energy": trial,
        "twice_intended_energy_floor": lower,
        "twice_generator_cross_block_norm_squared_upper": norm_sq,
        "cold_intended_probability_upper": str(bound),
    }


def outcome_effects(words, left, right):
    inventory = words[:, left] + words[:, right]
    defect = np.diag((inventory == 0).astype(float))
    balanced = np.diag((inventory == 1).astype(float))
    excess = np.diag((inventory == 2).astype(float))
    rows = {tuple(word): j for j, word in enumerate(words)}
    swapped = words.copy()
    swapped[:, [left, right]] = swapped[:, [right, left]]
    exchange = np.eye(len(words))[:, [rows[tuple(word)] for word in swapped]]
    even = balanced @ (np.eye(len(words)) + exchange) / 2
    odd = balanced - even
    effects = np.array([defect, even, odd, excess])
    np.testing.assert_array_equal(sum(effects), np.eye(len(words)))
    return effects


def readings(effects, state):
    return (state.conj() @ effects @ state).real.tolist()


def flight(twice, effects, lower, pulse, intended):
    h = twice / 2
    energy, basis = eigh(h)
    assert energy[1] - energy[0] > 0.99
    cold = basis[:, 0]
    prepared = pulse @ cold
    components = basis.T @ prepared
    odd = effects[2]
    joint = np.concatenate((effects, effects @ lower))
    term = abs(np.outer(components, components) * (basis.T @ odd @ basis))
    np.fill_diagonal(term, 0)
    output = []
    for t in WAITS:
        released = basis @ (np.exp(-1j * (energy - energy[0]) * t) * components)
        output.append({"wait": t, "terminal": readings(joint, released)})
    return {
        "cold_terminal": readings(joint, cold),
        "cold_intended_probability": float(sum(cold[intended] ** 2)),
        "source_pulse_mean_energy_increase": float(prepared @ h @ prepared - energy[0]),
        "terminal_odd_drift_envelope": float(2 * term.sum()),
        "bank": output,
    }


def audit():
    board, dimers, heads, _ = fork.mount()
    arm, start, entry, exit_port, left, right = outlet(board, dimers, heads)
    source, attached, spectator = dimers[0], dimers[arm], dimers[3 - arm]
    extra = (entry, exit_port, left, right)
    sites = sum(dimers, ()) + extra
    words = binary_words(sites, source, spectator, attached + extra)
    assert words.shape == (60, 10)
    slot = {port: index for index, port in enumerate(sites)}
    old_blanks = {fork.edge(*dimer) for dimer in dimers}
    distal_bridge = fork.edge(entry, exit_port)
    new_blanks = {fork.edge(start, entry), distal_bridge,
                  fork.edge(exit_port, left), fork.edge(left, right)}
    blanks = old_blanks | new_blanks
    assert not (blanks & heads.keys())
    assert blanks <= {fork.edge(*physical) for physical in board.seams}
    native = twice_generator(board, sites, words, heads, blanks)
    intended = (
        (words[:, slot[entry]] == 1)
        & (words[:, slot[exit_port]] == 1)
        & (words[:, slot[left]] + words[:, slot[right]] == 1)
        & (sum(words[:, slot[port]] for port in attached) == 1)
    )
    assert np.count_nonzero(intended) == 16
    frame = eigh(fork.SOURCE)[1]
    rest = np.eye(len(words) // 2)
    lower = np.kron(np.outer(frame[:, 0], frame[:, 0]), rest)
    pulse = np.kron(frame[:, ::-1] @ frame.T, rest)
    measured = outcome_effects(words, slot[left], slot[right])
    pulse_residual = columns()
    results = {
        "status": "exploratory calculation on a proposed charge-open extension",
        "source_dimers": [[int(port) for port in dimer] for dimer in dimers],
        "extra_blank_edges": sorted(new_blanks),
        "terminal_dimer": [left, right],
        "terminal_outcomes": [
            *OUTCOMES, *(f"{name}, lower source" for name in OUTCOMES)
        ],
        "signed_word_counts": [
            int(np.count_nonzero(words[:, slot[left]] + words[:, slot[right]] == charge))
            for charge in range(3)
        ],
        "terminal_isolated_balanced_exchange_gap": 1,
        "native_collar_calibration_residual": pulse_residual,
        "cold_inventory_bound": cold_bound(native, intended),
    }
    parent_cut = dict(heads)
    parent_cut[fork.edge(source[arm - 1], attached[0])] = 32
    for name, twice in (
        ("native", native),
        (
            "source coupling removed",
            twice_generator(board, sites, words, parent_cut, blanks),
        ),
        (
            "distal bridge closed",
            twice_generator(board, sites, words, heads, blanks - {distal_bridge}),
        ),
    ):
        results[name] = flight(twice, measured, lower, pulse, intended)
    return json.loads(json.dumps(results))


def check(read, saved):
    if isinstance(read, dict):
        assert read.keys() == saved.keys()
        for key in read:
            check(read[key], saved[key])
    elif isinstance(read, list):
        for left, right in zip(read, saved, strict=True):
            check(left, right)
    elif isinstance(read, float):
        np.testing.assert_allclose(read, saved, rtol=1e-8, atol=5e-11)
    else:
        assert read == saved


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--check", action="store_true")
    mode.add_argument("--record", type=Path)
    args = parser.parse_args()
    receipt = audit()
    if args.check:
        check(receipt, json.loads(RECEIPT.read_text()))
    if args.record:
        with args.record.open("x", encoding="utf-8") as output:
            output.write(json.dumps(receipt, indent=2) + "\n")
    print(json.dumps(receipt["cold_inventory_bound"], indent=2))
