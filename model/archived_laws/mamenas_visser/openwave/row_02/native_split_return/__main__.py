"""Qualify two compensator slots with archived address and returned sector records."""

import argparse
from functools import cache
import gzip
from itertools import combinations, pairwise
import json
from pathlib import Path

import numpy as np

from model.experiments.mamenas_visser_formation import dynamic_slice, reader

from ...observer_atlas.smart_batch.records import counts, digest, radius
from ..compensator_field import __main__ as electric

HERE = Path(__file__).parent
RECEIPT = HERE / "records.json.gz"
SEEDS = (418063, 418079)
STARTS = 2**18
ATTEMPTS = 12
MARKED = np.arange(6) >= 3
TOL = electric.TOL
RETURN_PORTS = {
    "split": ((185, 11), (185, 10)),
    "reversed": ((185, 10), (185, 11)),
    "local": ((185, 11), (1642, 11)),
}


@cache
def contact(p, q):
    """Verify signed sector dispositions on the whole two-qutrit input domain."""
    swap = np.eye(36).reshape(6, 6, 36).swapaxes(0, 1).reshape(36, 36)
    for orientation in (MARKED[:, None] & ~MARKED, ~MARKED[:, None] & MARKED):
        stay = np.eye(36)[:, orientation.ravel()]
        moved = swap @ stay
        for n in range(9):
            turn = dynamic_slice.rotation(p, q, n)
            product = np.kron(turn, turn)
            np.testing.assert_allclose(turn.conj().T @ turn, np.eye(6), atol=TOL)
            np.testing.assert_allclose(turn * (MARKED[:, None] != MARKED), 0, atol=TOL)
            np.testing.assert_allclose(moved.conj().T @ product @ stay, 0, atol=TOL)
            for sign in (1, -1):
                branch = product @ (stay + sign * moved) / 2
                for position in (stay, moved):
                    term = position.conj().T @ branch
                    np.testing.assert_allclose(
                        term.conj().T @ term, np.eye(9) / 4, atol=TOL
                    )
    return np.full(4, 0.25)


def occupancy(rng):
    # Compare against reference I_sector/3. The antisymmetric rates are
    # p0=(1-(1-q)/3)/2 and p1=(1-q/3)/2.
    result = []
    for q in (0, 1):
        chance = [(1 - (1 - q) / 3) / 2, (1 - q / 3) / 2]
        hits = rng.binomial(electric.SHOTS, chance)
        value = 0.5 + 3 * (hits[0] - hits[1]) / electric.SHOTS
        error = 6 * radius(electric.SHOTS)
        assert abs(value - q) < error
        result.append({"hits": hits.tolist(), "occupation": value, "error": error})
    return result


def route(rng, path, addresses):
    live = STARTS
    rows = []
    for a, b in pairwise(path):
        probabilities = contact(addresses[a][1], addresses[b][1])
        wait, advanced = live, 0
        retries = []
        for _ in range(ATTEMPTS):
            bank = counts(rng, probabilities, wait)
            assert bank.sum() == wait
            wait = int(bank[0] + bank[2])
            advanced += int(bank[1] + bank[3])
            retries.append(bank.tolist())
        rows.append({"contacts": [a, b], "sign_dispositions": retries, "stopped": wait})
        live = advanced
    probability = (1 - 2**-ATTEMPTS) ** (len(path) - 1)
    assert abs(live / STARTS - probability) <= radius(STARTS)
    # Projection on the first receiver is clear on every ordinary branch.
    ordinary = counts(rng, [0.5, 0, 0.5, 0], STARTS)
    assert ordinary[1] == ordinary[3] == 0
    return {
        "path": path,
        "retained_ledger": rows,
        "ordinary_first_contact": ordinary.tolist(),
        "completed": live,
        "stopped": STARTS - live,
        "completion_probability": probability,
        "completion_error": radius(STARTS),
    }


def circuit(neighbors, edges):
    for a in neighbors:
        for b, d in combinations(neighbors[a], 2):
            if d in neighbors[b]:
                loop = np.zeros(edges)
                for u, v in ((a, b), (b, d), (d, a)):
                    edge, sign = neighbors[u][v]
                    loop[edge] = sign / 4
                return [a, b, d, a], loop
    raise ValueError("No triangle recovered on enrolled contacts")


def measure_work(rng, field, path_currents, loop, mixed):
    # Independent single-field, terminal and signed midpoint readers.
    references = {}
    for kind, known, limit, signed in (
        ("signed_field", [-0.25, 0, 0.25], electric.FIELD_LIMIT, True),
        ("terminal_work", [0, 3 / 32, 1.0], electric.ENERGY_LIMIT, False),
        ("midpoint_work", [-3 / 32, 0, 3 / 32], electric.ENERGY_LIMIT, True),
    ):
        calibrated, observed, error = electric.bank(
            rng, np.array(known), limit, signed=signed
        )
        assert np.all(abs(observed - known) <= error)
        references[kind] = {
            "prepared": known,
            "hits": calibrated.tolist(),
            "error": error,
        }
    field_hits, reading, field_error = electric.bank(rng, field, 1, signed=True)
    left, right = reading
    field_prediction = left @ right.T
    prediction_error = (
        field_error
        * (np.abs(left).sum(axis=1)[:, None] + np.abs(right).sum(axis=1)[None, :])
        + field.shape[-1] * field_error**2
    )
    field_pair = field[0, :, None, :] + field[1, None, :, :]
    singles = np.sum(field**2, axis=-1) / 2
    paired = np.sum(field_pair**2, axis=-1) / 2
    solo_hits, solo_read, work_error = electric.bank(
        rng, singles, electric.ENERGY_LIMIT
    )
    pair_hits, pair_read, _ = electric.bank(rng, paired, electric.ENERGY_LIMIT)
    blank_hits, blank_read, _ = electric.bank(rng, np.array(0.0), electric.ENERGY_LIMIT)
    terminal = pair_read - solo_read[0, :, None] - solo_read[1, None, :] + blank_read
    assert np.all(abs(terminal - mixed) <= 4 * work_error)
    assert np.all(abs(terminal - field_prediction) <= prediction_error + 4 * work_error)

    with_A = np.sum((field[0, :, None, :] + field_pair) / 2 * path_currents, axis=-1)
    without_A = np.sum(field[1, None, :, :] * path_currents, axis=-1) / 2
    midpoint_hits, midpoint_read, signed_error = electric.bank(
        rng, np.array([with_A, without_A]), electric.ENERGY_LIMIT, signed=True
    )
    midpoint = midpoint_read[0] - midpoint_read[1]
    assert np.all(abs(midpoint - mixed) <= 2 * signed_error)
    assert np.all(
        abs(midpoint - field_prediction) <= prediction_error + 2 * signed_error
    )

    # Held added circulation cannot be inferred from charge or from an
    # unchanged transfer path. The terminal apparatus can see the difference.
    loop_pair = np.sum((field_pair + loop) ** 2, axis=-1) / 2
    np.testing.assert_allclose(loop_pair - paired, 3 / 32, atol=TOL)
    cycle_energy_hits, cycle_read, _ = electric.bank(
        rng, loop_pair, electric.ENERGY_LIMIT
    )
    cycle_difference = cycle_read - pair_read
    assert np.all(abs(cycle_difference - 3 / 32) <= 2 * work_error)
    assert np.all(cycle_difference - 2 * work_error > 0)
    cycle_edges = np.flatnonzero(loop)
    polarity = np.sign(loop[cycle_edges])
    before_after_hits, before_after, circulation_error = electric.bank(
        rng,
        np.array(
            [field_pair[0, 0, cycle_edges], (field_pair[0, 0] + loop)[cycle_edges]]
        ),
        1,
        signed=True,
    )
    cycle_deflection = float(polarity @ (before_after[1] - before_after[0]))
    assert abs(cycle_deflection - 3 / 4) <= 6 * circulation_error
    return {
        "independent_reference_banks": references,
        "field_hits": field_hits.tolist(),
        "field_prediction": field_prediction.round(10).tolist(),
        "field_prediction_error": prediction_error.round(10).tolist(),
        "blank_hits": int(blank_hits),
        "single_terminal_hits": solo_hits.tolist(),
        "paired_terminal_hits": pair_hits.tolist(),
        "terminal_connected": terminal.round(10).tolist(),
        "terminal_error": 4 * work_error,
        "midpoint_hits_with_and_without_left_load": midpoint_hits.tolist(),
        "midpoint_connected": midpoint.round(10).tolist(),
        "midpoint_error": 2 * signed_error,
        "circulation_signed_edge_hits_before_and_after": before_after_hits.tolist(),
        "circulation_signed_edge_deflection": cycle_deflection,
        "circulation_signed_edge_deflection_error": 6 * circulation_error,
        "circulation_terminal_hits": cycle_energy_hits.tolist(),
        "circulation_difference": cycle_difference.round(10).tolist(),
        "circulation_error": 2 * work_error,
    }


def acquire(archive, previous):
    cfg = json.loads(electric.local.PROTOCOL.read_bytes())
    if archive:
        assert (
            archive / "protocol.json"
        ).read_bytes() == electric.local.PROTOCOL.read_bytes()
    owners, gateways_read, gateways = electric.enrollment(archive, cfg)
    assert gateways_read == {
        int(k): v for k, v in json.loads(electric.ARCHIVE_WITNESS.read_bytes()).items()
    }
    words = (
        [reader.row(archive, 13, owner, "internal", 9).hex() for owner in owners]
        if archive
        else previous["raw_internal_rows"]
    )
    word_by_owner = {
        owner: int.from_bytes(bytes.fromhex(row)[:2], "little")
        for owner, row in zip(owners, words, strict=True)
    }
    assert all(word_by_owner[owner] == 2 for owner in electric.OWNERS)
    boundary, neighbors, lookup = electric.incidence(
        owners, gateways, cfg["internal_seams"]
    )
    assert len(gateways) == len(owners) - 1
    archive_blocked_gateways = [
        (a, b)
        for a, b in gateways
        if all(word_by_owner[o] & (1 << p) for o, p in (a, b))
    ]
    assert archive_blocked_gateways
    addresses = {index: address for address, index in lookup.items()}
    loads = [
        [lookup[owner, port] for port in electric.PORTS] for owner in electric.OWNERS
    ]
    work = {}
    loop_path, loop = circuit(neighbors, boundary.shape[1])
    np.testing.assert_array_equal(boundary @ loop, 0)
    for label, sockets in RETURN_PORTS.items():
        assert all(word_by_owner[o] & (1 << p) == 0 for o, p in sockets)
        seats = [lookup[address] for address in sockets]
        field, _ = electric.fields(seats, loads, boundary, neighbors)
        mixed = field[0] @ field[1].T
        path_currents = np.zeros((3, 3, boundary.shape[1]))
        paths = {}
        for i, start_a in enumerate(loads[0]):
            for j, start_b in enumerate(loads[1]):
                label_pair = f"{electric.PORTS[i]},{electric.PORTS[j]}"
                path_a = electric.shortest_path(
                    seats[0], start_a, lambda v: set(neighbors[v]) - {seats[1], start_b}
                )
                path_b = electric.shortest_path(
                    seats[1], start_b, lambda v: set(neighbors[v]) - {seats[0], start_a}
                )
                paths[label_pair] = (path_a, path_b)
                # The independently booked route currents use the same
                # neutral return and arrival as the retained transfers.
                for u, v in pairwise(path_b):
                    edge, sign = neighbors[u][v]
                    path_currents[i, j, edge] = sign
                charge = np.zeros(boundary.shape[0])
                charge[start_b], charge[seats[1]] = 1, -1
                np.testing.assert_array_equal(boundary @ path_currents[i, j], charge)
        stations = []
        for seed in SEEDS:
            rng = np.random.default_rng(seed)
            unique_paths = sorted(
                {tuple(path) for pair in paths.values() for path in pair}
            )
            recorded_paths = {p: route(rng, p, addresses) for p in unique_paths}
            both = {}
            for placement, (path_a, path_b) in paths.items():
                p_a = recorded_paths[tuple(path_a)]["completion_probability"]
                p_b = recorded_paths[tuple(path_b)]["completion_probability"]
                # The second schedule is opened only after the first completes.
                # A completed route clears its interior and the second route
                # avoids the new waiting address of the first mark.
                count = counts(rng, [1 - p_a, p_a * (1 - p_b), p_a * p_b], STARTS)
                assert abs(count[-1] / STARTS - p_a * p_b) <= radius(STARTS)
                both[placement] = count.tolist()
            stations.append(
                {
                    "seed": seed,
                    "archive_clear_and_sector_marked_references": occupancy(rng),
                    "routes": list(recorded_paths.values()),
                    "paired_schedules_A_stopped_B_stopped_both_arrived": both,
                    "work": measure_work(rng, field, path_currents, loop, mixed),
                }
            )
        work[label] = {
            "return_addresses": sockets,
            "placement_routes": paths,
            "connected_energy_prediction": np.where(abs(mixed) < TOL, 0, mixed)
            .round(10)
            .tolist(),
            "stations": stations,
        }
    return {
        "design_sha256": digest(HERE / "DESIGN.md"),
        "protocol_sha256": digest(electric.local.PROTOCOL),
        "archive_gateway_sha256": digest(electric.ARCHIVE_WITNESS),
        "source_excerpt_sha256": digest(electric.local.singleton.ARCHIVE),
        "archive_owners_in_order": owners,
        "raw_internal_rows": words,
        "untouched_gateway_pairs_with_both_endpoints_marked": archive_blocked_gateways,
        "addresses_in_index_order": list(addresses.values()),
        "starts_per_route": STARTS,
        "starts_per_calibration_counter": electric.SHOTS,
        "attempts_per_contact": ATTEMPTS,
        "circulation_addresses": [addresses[v] for v in loop_path],
        "circulation_units_per_contact": 0.25,
        "controls": work,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", type=Path)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    if args.write and not args.archive:
        parser.error("--write requires the formation archive")
    stored = None if args.write else json.loads(gzip.decompress(RECEIPT.read_bytes()))
    result = acquire(args.archive, stored)
    payload = (
        json.dumps(result, separators=(",", ":"), allow_nan=False) + "\n"
    ).encode()
    if args.write:
        RECEIPT.write_bytes(gzip.compress(payload, mtime=0))
    elif gzip.decompress(RECEIPT.read_bytes()) != payload:
        raise SystemExit(
            "The return and work replay differs from the committed records"
        )
    for mode, row in result["controls"].items():
        print(mode, row["connected_energy_prediction"])
        for station in row["stations"]:
            print(
                min(r["completed"] for r in station["routes"]),
                station["work"]["terminal_connected"][0][0],
                station["work"]["midpoint_connected"][0][0],
                station["work"]["circulation_difference"][0][0],
            )


if __name__ == "__main__":
    main()
