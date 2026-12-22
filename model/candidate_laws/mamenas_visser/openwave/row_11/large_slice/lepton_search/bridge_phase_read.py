"""Compare the phase of a prepared charged line across a matched-end bridge."""

import argparse
from hashlib import sha256
from itertools import product
import json
from pathlib import Path

import numpy as np

from ....clock_readout import signed_error
from . import bridge_line_read as line
from . import measure as native


HERE = Path(__file__).resolve().parent
BOOKINGS = HERE / "candidate_bridges" / "bridge-confirmed-bookings.json"
RECEIPT = HERE / "bridge-phase-read.json"
SOURCE_ROW = 4_405_301
SEEDS = (615451, 615463)
SHOTS = 2**21
SIGNS = tuple(product((1, -1), repeat=7))
ARMS = ("active", "parked", "dephased_source")
LAUNCHES = ("X", "Y")
LINE_PAIRS = ((0, 1), (1, 2))
ARRIVAL = 2.0**-7


def setups(candidate):
    path = candidate["path"]
    ends = tuple(map(tuple, candidate["clock_port_pairs"]))
    assert ends[0] == ends[1]
    legs = [
        ends[0],
        *line.internal_pairs(path["first_internal_relay"]),
        tuple(path["ports"][2:4]),
        *line.internal_pairs(path["second_internal_relay"]),
        ends[1],
    ]
    for trace in candidate["all_leg_traces"]:
        counts = [
            candidate["clipped_counts"][str(sweep)][leg]
            for leg, sweep in enumerate(trace)
        ]
        assert counts[0] == counts[-1] in candidate["replicated_settings"]
        references, gap = native.spectrum(*ends[0], counts[0])[1]
        basis = references[3:]
        turns = [
            native.sim.rotation(*pair, count)[3:, 3:]
            for pair, count in zip(legs, counts, strict=True)
        ]
        transports = []
        for signs in SIGNS:
            transport = np.eye(3, dtype=complex)
            for sign, turn in zip(signs, turns, strict=True):
                if sign < 0:
                    transport = turn @ transport
            transports.append(basis.conj().T @ transport @ basis)
        yield trace, counts, gap, np.array(transports)


def arrival_read(transports, pair, quadrature, sign, arm):
    left, right = np.eye(3)[list(pair)]
    third = np.eye(3)[next(axis for axis in range(3) if axis not in pair)]
    phase = 1 if quadrature == "X" else 1j
    plus, minus = [(left + polar * phase * right) / np.sqrt(2) for polar in (1, -1)]
    effects = np.column_stack((plus, minus, third)).conj().T
    if arm == "parked":
        transports = np.broadcast_to(np.eye(3), transports.shape)
    inputs = [(plus if sign > 0 else minus, 1.0)]
    if arm == "dephased_source":
        inputs = [(left, 0.5), (right, 0.5)]
    conditional = sum(
        weight * (abs(effects @ transports @ state) ** 2).mean(axis=0)
        for state, weight in inputs
    )
    np.testing.assert_allclose(conditional.sum(), 1, rtol=0, atol=2e-12)
    return np.r_[1 - ARRIVAL, ARRIVAL * conditional]


def run():
    source = BOOKINGS.read_bytes()
    seal = json.loads(source)
    candidate = next(
        item
        for item in seal["candidates"]
        if item["path"]["owner_rows"][0] == SOURCE_ROW
    )
    schedules = list(setups(candidate))
    family = (
        len(schedules) * len(SEEDS) * len(ARMS) * len(LINE_PAIRS) * len(LAUNCHES) * 2
    )
    comparisons = []
    for sweeps, counts, gap, transport in schedules:
        for seed in SEEDS:
            rng = np.random.default_rng([seed, *sweeps])
            for arm, pair, direction in product(ARMS, LINE_PAIRS, LAUNCHES):
                exact, estimated, radius, reads = 0.0, 0.0, 0.0, []
                for sign in (1, -1):
                    probabilities = arrival_read(transport, pair, direction, sign, arm)
                    observed = rng.multinomial(
                        SHOTS, probabilities / probabilities.sum()
                    )
                    arrived = int(observed[1:].sum())
                    exact += (
                        sign * (probabilities[1] - probabilities[2]) / (2 * ARRIVAL)
                    )
                    estimated += sign * (observed[1] - observed[2]) / (2 * arrived)
                    radius += signed_error(arrived, family) / 2
                    reads.append(observed.tolist())
                comparisons.append(
                    {
                        "sweeps": sweeps,
                        "clipped_settings": counts,
                        "endpoint_gap_radians_per_booked_tick": gap,
                        "seed": seed,
                        "arm": arm,
                        "line_pair": pair,
                        "quadrature": direction,
                        "counts_for_opposite_launch_signs": reads,
                        "exact_contrast": exact,
                        "counting_interval_99": [
                            estimated - radius,
                            estimated + radius,
                        ],
                    }
                )
    return {
        "archive_uri": seal["archive_uri"],
        "archive_etag": seal["archive_etag"],
        "same_end_port_pair": candidate["clock_port_pairs"][0],
        "source_core_row": SOURCE_ROW,
        "booking_receipt_sha256": sha256(source).hexdigest(),
        "starts_per_bank": SHOTS,
        "count_labels": ["no_arrival", "plus", "minus", "orthogonal_line"],
        "arrival_probability_per_original_start": ARRIVAL,
        "severed_gateway_arrival_probability": 0.0,
        "minimum_active_exact_contrast": min(
            row["exact_contrast"] for row in comparisons if row["arm"] == "active"
        ),
        "minimum_active_simultaneous_99_lower_bound": min(
            row["counting_interval_99"][0]
            for row in comparisons
            if row["arm"] == "active"
        ),
        "maximum_dephased_exact_contrast": max(
            abs(row["exact_contrast"])
            for row in comparisons
            if row["arm"] == "dephased_source"
        ),
        "comparisons": comparisons,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    result = run()
    payload = json.dumps(result, separators=(",", ":"), allow_nan=False) + "\n"
    if args.write:
        RECEIPT.write_text(payload)
    elif RECEIPT.read_text() != payload:
        raise SystemExit("Matched bridge phase counts differ")
    print(
        result["minimum_active_exact_contrast"],
        result["minimum_active_simultaneous_99_lower_bound"],
        result["maximum_dephased_exact_contrast"],
    )


if __name__ == "__main__":
    main()
