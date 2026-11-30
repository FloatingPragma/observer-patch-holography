"""Compare reversible preparation work with complete work on a returned route."""

import argparse
import gzip
import json
from pathlib import Path

import numpy as np
from scipy.sparse.linalg import splu

from model.experiments.mamenas_visser_formation import reader

from ...observer_atlas.smart_batch.records import digest, radius
from ..native_split_return import __main__ as split

HERE = Path(__file__).parent
RECEIPT = HERE / "records.json.gz"
STARTS = 2**15
SHOTS = 2**42
SEEDS = ((520193, 520211), (520219, 520231))
LOTS = {
    "00": (False, False),
    "10": (True, False),
    "01": (False, True),
    "11": (True, True),
}
STOCK = 1 / 4
MATERIAL = (3 / 8, 5 / 8)
BEFORE = 1 / 128
AFTER = 1 / 256
OFFER = 1 / 8192
FORCED = 1 / 512
PAIR = 1 / 8
CIRCULATION = 3 / 32
INSTRUMENTS = {
    "gradient": (False, 0),
    "circulation": (True, 0),
    "pair_store": (True, PAIR),
}


def enroll(archive):
    receipt = json.loads(gzip.decompress(split.RECEIPT.read_bytes()))
    cfg = json.loads(split.electric.local.PROTOCOL.read_bytes())
    owners, captured, gateways = split.electric.enrollment(archive, cfg)
    if archive:
        assert (
            archive / "protocol.json"
        ).read_bytes() == split.electric.local.PROTOCOL.read_bytes()
        assert [
            reader.row(archive, 13, owner, "internal", 9).hex() for owner in owners
        ] == receipt["raw_internal_rows"]
    assert captured == {
        int(k): v
        for k, v in json.loads(split.electric.ARCHIVE_WITNESS.read_bytes()).items()
    }
    boundary, neighbors, lookup = split.electric.incidence(
        owners, gateways, cfg["internal_seams"]
    )
    addresses = tuple(lookup)
    paths = receipt["controls"]["split"]["placement_routes"]["1,1"]
    assert not set(paths[0]) & set(paths[1])
    assert [addresses[path[0]] for path in paths] == list(split.RETURN_PORTS["split"])
    assert [addresses[path[-1]] for path in paths] == [
        (owner, 1) for owner in split.electric.OWNERS
    ]
    for path in paths:
        for tail, head in zip(path, path[1:]):
            assert head in neighbors[tail]
            split.contact(addresses[tail][1], addresses[head][1])
            split.contact(addresses[head][1], addresses[tail][1])
    loop, signed = split.circuit(neighbors, boundary.shape[1])
    assert [list(addresses[k]) for k in loop] == receipt["circulation_addresses"]
    np.testing.assert_array_equal(boundary @ signed, 0)
    return boundary, neighbors, paths, addresses, loop, signed


def booked_fields(boundary, neighbors, paths, cycle):
    laplacian = boundary @ boundary.T
    inverse = splu(laplacian[1:, 1:].tocsc())

    def field(return_address, held_address):
        q = np.zeros(boundary.shape[0])
        q[return_address] -= 1
        q[held_address] += 1
        candidate = boundary.T @ np.r_[0.0, inverse.solve(q[1:])]
        np.testing.assert_allclose(boundary @ candidate, q, atol=split.TOL, rtol=0)
        return candidate

    legs = [np.asarray([field(path[0], vertex) for vertex in path]) for path in paths]
    # Use the corresponding signed, booked edge to read every successful
    # translation in either direction. The cycle is switched only at the cut.
    for side, path in enumerate(paths):
        other = legs[1 - side]
        for reference in (other[0], other[-1]):
            readings = legs[side] + reference
            energies = np.sum(readings**2, axis=1) / 2
            for row, (tail, head) in enumerate(zip(path, path[1:])):
                edge, orientation = neighbors[tail][head]
                midpoint = (
                    orientation * (readings[row, edge] + readings[row + 1, edge]) / 2
                )
                np.testing.assert_allclose(
                    midpoint, energies[row + 1] - energies[row], atol=split.TOL, rtol=0
                )
    for leg in legs:
        np.testing.assert_allclose(leg @ cycle, 0, atol=split.TOL, rtol=0)
    assert cycle @ cycle / 2 == CIRCULATION
    return legs


def traverse(rng, position, offered, path, reverse):
    attempts = np.zeros(STARTS, dtype=np.int32)
    last = len(path) - 1
    source_stages = range(last, 0, -1) if reverse else range(last)
    delta = -1 if reverse else 1
    tally = []
    for before in source_stages:
        eligible = np.flatnonzero(offered & (position == before))
        banks = []
        for _ in range(split.ATTEMPTS):
            verdict = rng.integers(0, 4, size=len(eligible))
            banks.append(np.bincount(verdict, minlength=4).tolist())
            attempts[eligible] += 1
            advance = (verdict & 1) == 1
            position[eligible[advance]] += delta
            eligible = eligible[~advance]
        tally.append(
            {
                "contact": [path[before], path[before + delta]],
                "attempt_sign_stay_move": banks,
                "stopped": int(len(eligible)),
            }
        )
    return attempts, tally


def observed_cycle(rng, paths, enabled):
    present = np.zeros((2, STARTS), dtype=np.int16)
    load_attempts, return_attempts = np.zeros((2, STARTS), dtype=np.int32)
    arm_visits = []
    end = np.array([len(path) - 1 for path in paths])
    opened = np.full(STARTS, True)
    for k, path in enumerate(paths):
        if enabled[k]:
            trials, log = traverse(rng, present[k], opened, path, reverse=False)
            load_attempts += trials
            arm_visits.append(
                {
                    "translation": log,
                    "offered": int(opened.sum()),
                    "not_offered_after_refusal": int(STARTS - opened.sum()),
                }
            )
            opened &= present[k] == end[k]
        else:
            arm_visits.append(
                {"translation": [], "offered": 0, "not_offered_by_design": STARTS}
            )
    cutoff = present.copy()
    resolved = opened
    emergency_hops = np.zeros(STARTS, dtype=np.int32)
    for k in (1, 0):
        trials, log = traverse(rng, present[k], present[k] > 0, paths[k], reverse=True)
        return_attempts += trials
        needs_fixture = present[k].copy()
        emergency_hops += needs_fixture
        arm_visits[k].update(
            {
                "reverse": log,
                "forced_reset_hops": np.bincount(
                    needs_fixture, minlength=len(paths[k])
                ).tolist(),
            }
        )
        # An explicit supplied exchange walks each remaining booked edge.
        for depth in range(len(paths[k]) - 1, 0, -1):
            present[k, present[k] == depth] -= 1
    np.testing.assert_array_equal(present, 0)
    # This joint occurrence tape retains the link between the two refusals
    # and the before- and after-cut operating debits.
    joint = np.column_stack((cutoff.T, load_attempts, return_attempts, emergency_hops))
    pairs, weight = np.unique(joint, axis=0, return_counts=True)
    np.testing.assert_equal(weight.sum(), STARTS)
    return {
        "requested_loads": enabled,
        "address_restore_count": STARTS,
        "observed_arrival_count": int(resolved.sum()),
        "forward_refusal_count": int((~resolved).sum()),
        "forced_return_trial_count": int(np.count_nonzero(emergency_hops)),
        "arm_visits": arm_visits,
        "coupled_counts": np.column_stack((pairs, weight)).tolist(),
    }


def meter(rng, value, limit):
    assert np.max(np.abs(value)) <= limit + split.TOL
    probabilities = np.round(
        np.clip((np.asarray(value) + limit) / (2 * limit), 0, 1), 13
    )
    hits = rng.binomial(SHOTS, probabilities)
    measured = 2 * limit * (hits / SHOTS) - limit
    return np.asarray(hits).tolist(), measured, radius(SHOTS, width=2 * limit)


def readings(rng, tape, paths, field, cycle, settings):
    use_cycle, pair_store = settings
    rows = np.asarray(tape["coupled_counts"])
    pa, pb, before_count, after_count, forced, frequency = rows.T
    observed = np.asarray(tape["requested_loads"])
    end = np.array([len(path) - 1 for path in paths])
    arrived = np.all(rows[:, :2] == np.where(observed, end, 0), axis=1)
    assert frequency[arrived].sum() == tape["observed_arrival_count"]
    pair = (pa == end[0]) & (pb == end[1])
    gradient = field[0][pa] + field[1][pb]
    electrical = np.einsum("ij,ij->i", gradient, gradient) / 2
    loop_work = CIRCULATION * pair * use_cycle
    electrical += loop_work
    material = (
        STOCK
        + MATERIAL[0] * (pa == end[0])
        + MATERIAL[1] * (pb == end[1])
        + pair_store * pair
    )
    holding = electrical + material
    before = BEFORE + OFFER * before_count
    after = AFTER + OFFER * after_count + FORCED * forced
    booked = {
        "gross_to_cut": (holding + before, 64),
        "signed_after_cut": (after - holding, 64),
        "returned_holding": (holding, 64),
        "electric_to_cut": (electrical, 64),
        "circle_switch": (loop_work, 1),
        "opening_and_forward_cost": (before, 2),
        "reverse_cost_before_fixture": (AFTER + OFFER * after_count, 2),
        "forced_exchange_cost": (FORCED * forced, 2),
        "net_cycle": (before + after, 2),
    }
    output = {}
    for cohort, keep in (
        ("all", frequency > 0),
        ("arrived", arrived),
        ("refused", ~arrived),
    ):
        if not keep.any():
            continue
        saved = {}
        values = {}
        for name, (data, limit) in booked.items():
            exact = np.average(data[keep], weights=frequency[keep])
            hits, read, err = meter(rng, exact, limit)
            assert abs(read - exact) <= err
            saved[name] = {"hits": hits, "reading": float(read), "radius": err}
            values[name] = float(read)
        for balance in (
            (("gross_to_cut", 1), ("signed_after_cut", 1), ("net_cycle", -1)),
            (
                ("gross_to_cut", 1),
                ("opening_and_forward_cost", -1),
                ("returned_holding", -1),
            ),
            (
                ("signed_after_cut", 1),
                ("returned_holding", 1),
                ("reverse_cost_before_fixture", -1),
                ("forced_exchange_cost", -1),
            ),
        ):
            residual = sum(orientation * values[term] for term, orientation in balance)
            bound = sum(saved[term]["radius"] for term, _ in balance)
            assert abs(residual) <= bound
        output[cohort] = saved
    held_gradient = (
        field[0][-1 if observed[0] else 0] + field[1][-1 if observed[1] else 0]
    )
    held = held_gradient + cycle * (use_cycle and observed.all())
    signed_hits, signed_read, signed_error = meter(rng, held, 1)
    field_forecast = np.sum(signed_read**2) / 2
    field_error = (
        signed_error * np.abs(signed_read).sum()
        + len(signed_read) * signed_error**2 / 2
    )
    held_energy = output["arrived"]["electric_to_cut"]
    assert (
        abs(field_forecast - held_energy["reading"])
        <= field_error + held_energy["radius"]
    )
    return {
        "count_banks": output,
        "held_signed_field_hits": signed_hits,
        "field_energy_forecast": float(field_forecast),
        "field_energy_forecast_radius": float(field_error),
    }


def contrast(lots, terms, cohort):
    contrasts, bound = 0, 0
    for lot, sign in (("00", 1), ("10", -1), ("01", -1), ("11", 1)):
        bank = lots[lot]["count_banks"][cohort]
        for term, orientation in terms:
            contrasts += sign * orientation * bank[term]["reading"]
            bound += bank[term]["radius"]
    return {"reading": contrasts, "radius": bound}


def instrument(rng, tapes, paths, field, cycle, settings):
    milestones = {}
    for label, known, limit in (
        ("signed_work", [-57.05, 0, 57.05], 64),
        ("readback_positive_and_negative", [-PAIR, 0, PAIR], 1),
        ("operating_store", [-FORCED, 0, OFFER, FORCED], 2),
        ("field_polarity", [-0.25, 0, 0.25], 1),
    ):
        hits, observed, error = meter(rng, known, limit)
        assert np.all(abs(observed - known) <= error)
        milestones[label] = {"hits": hits, "expected": known, "radius": error}
    lots = {
        name: readings(rng, tape, paths, field, cycle, settings)
        for name, tape in tapes.items()
    }
    forward = (
        ("gross_to_cut", 1),
        ("opening_and_forward_cost", -1),
        ("electric_to_cut", -1),
    )
    refund = (("returned_holding", 1), ("electric_to_cut", -1))
    reversal = (
        ("reverse_cost_before_fixture", 1),
        ("forced_exchange_cost", 1),
        ("signed_after_cut", -1),
        ("electric_to_cut", -1),
    )
    results = {
        "all_started_net": contrast(lots, (("net_cycle", 1),), "all"),
        "arrived_net": contrast(lots, (("net_cycle", 1),), "arrived"),
        "arrived_electric": contrast(lots, (("electric_to_cut", 1),), "arrived"),
        "arrived_from_forward": contrast(lots, forward, "arrived"),
        "arrived_from_refund": contrast(lots, refund, "arrived"),
        "arrived_from_reversal": contrast(lots, reversal, "arrived"),
    }
    for name in (
        "arrived_from_forward",
        "arrived_from_refund",
        "arrived_from_reversal",
    ):
        value = results[name]
        assert abs(value["reading"] - settings[1]) <= value["radius"]
    return {"calibration_banks": milestones, "lots": lots, "connected_work": results}


def acquire(archive):
    boundary, neighbors, paths, addresses, loop, cycle = enroll(archive)
    field = booked_fields(boundary, neighbors, paths, cycle)
    stations = []
    for route_seed, meter_seed in SEEDS:
        transport_rng = np.random.default_rng(route_seed)
        meter_rng = np.random.default_rng(meter_seed)
        tapes = {
            lot: observed_cycle(transport_rng, paths, enabled)
            for lot, enabled in LOTS.items()
        }
        calibrated = {
            label: instrument(meter_rng, tapes, paths, field, cycle, settings)
            for label, settings in INSTRUMENTS.items()
        }
        connected = {k: v["connected_work"] for k, v in calibrated.items()}
        for key, difference, left, right in (
            ("arrived_electric", CIRCULATION, "circulation", "gradient"),
            ("arrived_electric", 0, "pair_store", "circulation"),
            ("arrived_from_forward", PAIR, "pair_store", "circulation"),
            ("arrived_from_refund", PAIR, "pair_store", "circulation"),
            ("arrived_from_reversal", PAIR, "pair_store", "circulation"),
            ("all_started_net", 0, "pair_store", "circulation"),
        ):
            a, b = connected[left][key], connected[right][key]
            assert (
                abs(a["reading"] - b["reading"] - difference)
                <= a["radius"] + b["radius"]
            )
        stations.append(
            {
                "seeds": [route_seed, meter_seed],
                "complete_observer_route_tape": tapes,
                "work_instruments": calibrated,
            }
        )
    return {
        "design_sha256": digest(HERE / "DESIGN.md"),
        "split_receipt_sha256": digest(split.RECEIPT),
        "starts_per_lot": STARTS,
        "starts_per_work_counter": SHOTS,
        "contact_attempt_limit": split.ATTEMPTS,
        "paths": [[addresses[vertex] for vertex in path] for path in paths],
        "loop": [addresses[vertex] for vertex in loop],
        "work_schedule": {
            "primed_stock_and_return": STOCK,
            "supplied_single_holds": MATERIAL,
            "opening_cost": BEFORE,
            "reset_cost": AFTER,
            "per_offer_cost": OFFER,
            "per_forced_exchange_cost": FORCED,
            "pair_store_control": PAIR,
        },
        "stations": stations,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", type=Path)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    if args.write and not args.archive:
        parser.error("--write requires the authenticated formation archive")
    result = acquire(args.archive)
    data = (json.dumps(result, separators=(",", ":"), allow_nan=False) + "\n").encode()
    if args.write:
        RECEIPT.write_bytes(gzip.compress(data, mtime=0))
    elif gzip.decompress(RECEIPT.read_bytes()) != data:
        raise SystemExit("Closed-return receipt differs from the replay")
    for station in result["stations"]:
        for lot, tape in station["complete_observer_route_tape"].items():
            print(
                lot, tape["observed_arrival_count"], tape["forced_return_trial_count"]
            )
        for label, level in station["work_instruments"].items():
            print(label, level["connected_work"])


if __name__ == "__main__":
    main()
