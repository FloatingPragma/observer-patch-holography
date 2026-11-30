"""Read source and terminal clock lines on archived settings in a retained bridge."""

import argparse
import gzip
from hashlib import sha256
from itertools import product
import json
from math import log, sqrt
from pathlib import Path

import numpy as np

from . import measure as native


SHOTS = 2**22
SEEDS = (518913, 518929)
RECEIPT = Path(__file__).with_name("bridge-line-read.json.gz")


def internal_pairs(ports):
    return [
        next(pair for pair in native.law.LABELLING if set(pair) == {a, b})
        for a, b in zip(ports, ports[1:])
    ]


def compare_schedule(candidate, sweeps):
    path = candidate["path"]
    rows, ports = path["owner_rows"], path["ports"]
    first_relay, second_relay = path["first_internal_relay"], path["second_internal_relay"]
    addresses = [(rows[0], ports[0]), *[(rows[1], p) for p in first_relay],
                 *[(rows[3], p) for p in second_relay], (rows[5], ports[5])]
    assert len(addresses) == len(set(addresses)) == 8
    first_gate, last_gate = map(tuple, candidate["clock_port_pairs"])
    assert first_gate == last_gate
    legs = [first_gate, *internal_pairs(first_relay), tuple(ports[2:4]),
            *internal_pairs(second_relay), last_gate]
    counts = [candidate["clipped_counts"][str(sweep)][j] for j, sweep in enumerate(sweeps)]
    assert counts[0] == counts[-1] and counts[0] in candidate["replicated_settings"]
    readers, gap = native.spectrum(*first_gate, counts[0])[1]
    rays = readers[3:]
    turns = [native.sim.rotation(*pair, count)[3:, 3:] for pair, count in zip(legs, counts, strict=True)]
    np.testing.assert_allclose(turns[3], np.eye(3), atol=2e-12, rtol=0)

    signs = list(product((1, -1), repeat=len(legs)))
    far_per_sign = 4.0 ** -len(legs)
    accepted = np.empty((len(signs), 3, 3))
    for i, word in enumerate(signs):
        # Only the history swapping at every booking can reach the final site.
        # Each swap contributes sign/2 to that branch's amplitude.
        transport = np.eye(3, dtype=complex)
        for sign, turn in zip(word, turns, strict=True):
            if sign < 0:
                transport = turn @ transport
        amplitudes = rays.conj().T @ transport @ rays
        accepted[i] = far_per_sign * np.abs(amplitudes.T) ** 2

    np.testing.assert_allclose(accepted.sum(axis=2), far_per_sign, atol=2e-14, rtol=0)
    far = 2.0 ** -len(legs)
    parked = np.broadcast_to(far_per_sign * np.eye(3), accepted.shape)
    laboratory = []
    for seed in SEEDS:
        rng = np.random.default_rng([seed, rows[0], *sweeps])
        arms = {}
        for name, array in (("retained", accepted), ("turns_parked", parked)):
            arms[name] = []
            for line in range(3):
                probability = np.r_[1 - far, array[:, line].ravel()]
                draw = rng.multinomial(SHOTS, probability / probability.sum())
                arms[name].append({
                    "no_arrival": int(draw[0]),
                    "arrival_by_sign_and_terminal_line": draw[1:].reshape(-1, 3).tolist(),
                })
        laboratory.append({"seed": seed, "arms": arms})
    return {
        "source_core_row": rows[0],
        "sweeps": sweeps,
        "legs": legs,
        "clipped_settings": counts,
        "common_gap_radians_per_booking": gap,
        "arrival_per_original_start": far,
        "cut_gateway_arrival_per_original_start": 0,
        "terminal_line_given_arrival": (accepted.sum(axis=0) / far).tolist(),
        "laboratories": laboratory,
    }


def run(paths):
    sources = [path.read_bytes() for path in paths]
    cases = [
        compare_schedule(candidate, sweeps)
        for data in sources
        for candidate in json.loads(data)["candidates"]
        if candidate["same_ordered_clock_pair"]
        for sweeps in candidate["all_leg_traces"]
        if candidate["clipped_counts"][str(sweeps[0])][0] in candidate["replicated_settings"]
    ]
    assert cases
    keys = {(case["source_core_row"], tuple(case["sweeps"])) for case in cases}
    assert len(keys) == len(cases)
    lower_bounds = []
    comparisons = len(cases) * len(SEEDS) * 3
    for case in cases:
        for lab in case["laboratories"]:
            for line, read in enumerate(lab["arms"]["retained"]):
                arrivals = np.sum(read["arrival_by_sign_and_terminal_line"], axis=0)
                total = int(arrivals.sum())
                lower_bounds.append(
                    arrivals[line] / total - sqrt(log(2 * comparisons / 0.01) / (2 * total))
                )
            for line, read in enumerate(lab["arms"]["turns_parked"]):
                arrivals = np.sum(read["arrival_by_sign_and_terminal_line"], axis=0)
                assert arrivals[line] == arrivals.sum()
    return {
        "scope": "prepared endpoint clock lines and consecutive retained comparisons using archived settings",
        "input_receipt_sha256": [sha256(data).hexdigest() for data in sources],
        "shots_per_source_line_and_arm": SHOTS,
        "minimum_same_line_probability_given_arrival": min(
            np.diag(case["terminal_line_given_arrival"]).min() for case in cases
        ),
        "simultaneous_99_lower_bound_same_line_given_arrival": min(lower_bounds),
        "sign_order": "lexicographic product of (+1,-1), aligned with the seven bookings",
        "cases": cases,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("tapes", type=Path, nargs="+")
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    result = run(args.tapes)
    data = (json.dumps(result, separators=(",", ":")) + "\n").encode()
    if args.write:
        RECEIPT.write_bytes(gzip.compress(data, mtime=0))
    elif gzip.decompress(RECEIPT.read_bytes()) != data:
        raise SystemExit("Bridge clock-line records differ")
    for case in result["cases"]:
        diagonal = np.diag(case["terminal_line_given_arrival"])
        print(case["source_core_row"], case["sweeps"], np.round(diagonal, 6))
    print(f"Simultaneous 99% lower bound: {result['simultaneous_99_lower_bound_same_line_given_arrival']:.6f}")


if __name__ == "__main__":
    main()
