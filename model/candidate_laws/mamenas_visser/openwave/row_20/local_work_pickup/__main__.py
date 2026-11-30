"""Read a fresh signed source key using one local work store on an archived circuit."""

import argparse
from itertools import product
import json
from pathlib import Path

import numpy as np


from ...observer_atlas.smart_batch.records import digest
from ...row_11.large_slice.boson_search import photon_routes_held as held
from ...row_11.large_slice.boson_search import photon_routes_replay as routes
from ...row_11.large_slice.boson_search.closed_return.__main__ import enroll
from ...row_11.large_slice.boson_search.cross_owner_field.__main__ import (
    FACES,
    PICKUP,
    SOURCE,
    STEP,
    circuit_carrier,
)
from ..independent_rod import measure as survey
from ..relay_cut import __main__ as relay

HERE = Path(__file__).parent
OUT = HERE / "records.json"
BIAS = 0.25
COS, SIN = 0.8, 0.6
ERROR = 0.0001
THRESHOLD = 0.0002
STARTS = 2**16
STOPS = tuple(range(1, 7))
TOL = 1e-12


def opposite_pickup(cycle):
    source_index = next(i for i, row in enumerate(cycle) if row["owner"] == SOURCE[0])
    return tuple(cycle[(source_index + 3) % len(cycle)]["gateway"][0])


def pickup_mode(curl, full_curl, draws, endpoint):
    owner, port = endpoint
    index = next(i for i, record in enumerate(draws) if record["owner"] == owner)
    spanning = full_curl[-1]
    face_block = curl[index * len(FACES) : (index + 1) * len(FACES)]
    face, row = next(
        (face, row)
        for face, row in zip(FACES, face_block, strict=True)
        if port in face and row @ spanning
    )
    return face, row / np.linalg.norm(row)


def terminal_reference(topology, original, receivers):
    """Verify held archive responses at both of the prospective receiver owners."""
    owners = topology["enrolled_owners"]
    indices = [
        next(i for i, o in enumerate(owners) if o["row"] == row) for row, _ in receivers
    ]
    ports = [port for _, port in receivers]
    checks = []

    def read(**record):
        for a, b in zip(indices, ports, strict=True):
            np.testing.assert_array_equal(
                record["native_material"][a, b], record["parked_material"][a, b]
            )
        checks.append([record["start"], record["lag"]])

    dates = json.loads(held.DESIGN.read_text())["held_parked_sweeps"]
    result = routes.run(
        tuple(s - 1 for s in dates),
        topology=topology,
        source=original,
        record_booking=read,
    )
    assert len(checks) == 320
    return {
        "appointments": checks,
        "archive_comparison_bits": result["original_distinct_comparison_bits_checked"],
        "archive_terminal_bits": result["original_terminal_bits_checked"],
        "largest_ordinary_paired_material_difference": 0,
    }


def booked_range(cycle, receivers):
    owners = [row["owner"] for row in cycle]
    gateways = [tuple(map(tuple, row["gateway"])) for row in cycle]
    graph = survey.graph(owners, gateways)
    tree = survey.shortest_routes(graph, SOURCE)
    result = {}
    for name, endpoint in receivers.items():
        path = survey.path_to(SOURCE, endpoint, tree)
        directions = (("outward", path), ("reciprocal", list(reversed(path))))
        banks = {}
        for index, (orientation, route) in enumerate(directions):
            assert all(
                second in graph[first] for first, second in zip(route, route[1:])
            )
            banks[orientation] = {
                "echo": relay.echo(
                    route, np.random.default_rng([203201, index, endpoint[0]])
                ),
                "marker": relay.marker(
                    route, np.random.default_rng([203202, index, endpoint[0]])
                ),
                "path": route,
            }
        result[name] = banks
    return result


def field_trial(boundary, curl, source, pickup, key, bias, booked):
    """Keep source and pickup on separate stores and check each work exchange."""
    curr = np.zeros_like(source)
    old = np.zeros_like(source)
    previous_energy = 0.0
    store = bias
    records = []
    for step in STOPS:
        magnetic = curl @ curr
        e_before = (old - curr) / STEP
        e_free = e_before + STEP * (curl.T @ magnetic)
        midpoint = (e_before + e_free) / 2
        source_current = np.zeros_like(curr)
        pickup_current = np.zeros_like(curr)
        if step == 1:
            incoming = float(source @ midpoint)
            assert abs(incoming) < TOL
            source_current = (incoming - key) * source / STEP
            source_debit = (key**2 - incoming**2) / 2
        incident = float(pickup @ midpoint)
        if step == booked:
            mixed = COS * incident + SIN * bias
            store = COS * bias - SIN * incident
            pickup_current = (incident - mixed) * pickup / STEP
        current = source_current + pickup_current
        e_after = e_free - STEP * current
        next_value = curr - STEP * e_after
        e_mid = (e_before + e_after) / 2
        field_energy = (e_after @ e_after + magnetic @ (curl @ next_value)) / 2
        source_work = -STEP * (source_current @ e_mid)
        pickup_work = -STEP * (pickup_current @ e_mid)
        work = source_work + pickup_work
        np.testing.assert_allclose(
            field_energy - previous_energy, work, atol=TOL, rtol=0
        )
        np.testing.assert_allclose(boundary @ current, 0, atol=TOL, rtol=0)
        np.testing.assert_allclose(boundary @ e_after, 0, atol=TOL, rtol=0)
        if step == 1:
            np.testing.assert_allclose(source_debit, source_work, atol=TOL, rtol=0)
        if step == booked:
            np.testing.assert_allclose(
                (store**2 - bias**2) / 2, -pickup_work, atol=TOL, rtol=0
            )
        records.append(
            [
                incident,
                float(pickup @ curr),
                float(source_work),
                float(pickup_work),
                float(field_energy),
            ]
        )
        old, curr = curr, next_value
        previous_energy = field_energy
    np.testing.assert_allclose(
        previous_energy + (store**2 - bias**2) / 2, source_debit, atol=TOL, rtol=0
    )
    return {
        "source_debit": source_debit,
        "local_store_before_after": [bias**2 / 2, store**2 / 2],
        "local_store_minus_vacuum_energy": (store**2 - (COS * bias) ** 2) / 2,
        "midpoint_circulation_source_work_pickup_work_field_energy": records,
    }


def decode(signed_energy, orientation):
    # No remote record enters the decoder. The sign of the local bias is
    # available at the work store and is set by its separate calibration.
    return np.where(
        abs(signed_energy) <= THRESHOLD,
        2,
        np.where(signed_energy * orientation < 0, 0, 1),
    )


def bank(rng, energies, orientation):
    keys = rng.integers(0, 2, STARTS)
    readings = np.asarray(energies)[keys] + rng.uniform(-ERROR, ERROR, STARTS)
    read = decode(readings, orientation)
    return np.bincount(3 * keys + read, minlength=6).reshape(2, 3).tolist()


def meter_calibration():
    labs = {}
    for seed in (203203, 203209):
        rng = np.random.default_rng(seed)
        local_reference = np.array([1 / 64, -1 / 64])
        energies = ((COS * BIAS - SIN * local_reference) ** 2 - (COS * BIAS) ** 2) / 2
        words = bank(rng, energies, 1)
        assert words[0][1:] == [0, 0] and words[1][::2] == [0, 0]
        blank = bank(rng, [0, 0], 1)
        assert blank[0][:2] == blank[1][:2] == [0, 0]
        labs[str(seed)] = dict(known_local_reference=words, vacuum=blank)
    return labs


def comparisons(boundary, curl, source, pickup, independent_seed):
    results = {}
    for step, (arm, source_keys, bias) in product(
        STOPS,
        (
            ("signed", (1, -1), BIAS),
            ("reverse_bias", (1, -1), -BIAS),
            ("no_bias", (1, -1), 0.0),
            ("vacuum", (0, 0), BIAS),
        ),
    ):
        tests = [
            field_trial(boundary, curl, source, pickup, key, bias, step)
            for key in source_keys
        ]
        allowance = [test["local_store_minus_vacuum_energy"] for test in tests]
        np.testing.assert_allclose(
            tests[0]["source_debit"], tests[1]["source_debit"], atol=TOL, rtol=0
        )
        direction = -1 if bias < 0 else 1
        if arm == "no_bias":
            np.testing.assert_allclose(allowance[0], allowance[1], atol=TOL, rtol=0)
        banks = {
            str(seed): bank(
                np.random.default_rng([seed, independent_seed, step]),
                allowance,
                direction,
            )
            for seed in (203211, 203213)
        }
        guaranteed = all(
            allowed == key
            for key, value in enumerate(allowance)
            for allowed in decode(np.array([value - ERROR, value + ERROR]), direction)
        )
        if arm == "vacuum":
            assert all(w[0][:2] == w[1][:2] == [0, 0] for w in banks.values())
        if guaranteed:
            assert all(
                w[0][1:] == [0, 0] and w[1][::2] == [0, 0] for w in banks.values()
            )
        results[f"{step}/{arm}"] = {
            "local_energies_minus_vacuum": allowance,
            "work_ledger_by_key": tests,
            "counts": banks,
            "both_keys_resolved_within_meter_error": guaranteed,
        }
    # Parked meter by definition reports no local debit. Keep an explicit
    # numeric ledger so source work and free field evolution are still checked.
    results["parked"] = {
        "by_key": [
            field_trial(boundary, curl, source, pickup, key, 0, None) for key in (1, -1)
        ]
    }
    return results


def acquire():
    topology, original, selected, orientations, *_ = enroll()
    boundary, local, expanded, _, geometry = circuit_carrier(
        topology, selected, orientations
    )
    cycle = geometry["cycle"]
    receivers = {"adjacent": PICKUP, "held": opposite_pickup(cycle)}
    fields = {
        name: pickup_mode(local, expanded, cycle, endpoint)
        for name, endpoint in {"source": SOURCE, **receivers}.items()
    }
    clocks = booked_range(cycle, receivers)
    results = {}
    for range_name in receivers:
        source, pickup = (fields[k][1] for k in ("source", range_name))
        assert source @ pickup == 0
        rec = {}
        for variant, curl in (("local_faces", local), ("spanning_face", expanded)):
            pairing = float((curl @ pickup) @ (curl @ source))
            courant = float(STEP**2 * np.linalg.eigvalsh(curl @ curl.T)[-1])
            assert courant < 4
            formal_first = 2 if abs(pairing) > TOL else None
            for direction, pair in (
                ("outward", (source, pickup)),
                ("reciprocal", (pickup, source)),
            ):
                independent_seed = (
                    4 * (range_name == "held")
                    + 2 * (variant == "spanning_face")
                    + (direction == "reciprocal")
                )
                trials = comparisons(boundary, curl, *pair, independent_seed)
                first = next(
                    (
                        i
                        for i in STOPS
                        if trials[f"{i}/signed"][
                            "both_keys_resolved_within_meter_error"
                        ]
                    ),
                    None,
                )
                assert first == formal_first
                actual_incident = trials["2/signed"]["work_ledger_by_key"][0][
                    "midpoint_circulation_source_work_pickup_work_field_energy"
                ][1][0]
                np.testing.assert_allclose(
                    actual_incident, -(STEP**2) * pairing / 2, atol=TOL, rtol=0
                )
                if first is not None:
                    assert trials[f"{first}/reverse_bias"][
                        "both_keys_resolved_within_meter_error"
                    ]
                rec[f"{variant}/{direction}"] = dict(
                    first_local_key_step=first,
                    source_pickup_curl_pairing=pairing,
                    courant=courant,
                    banks=trials,
                )
        results[range_name] = rec
    return {
        "design_sha256": digest(HERE / "DESIGN.md"),
        "source": SOURCE,
        "receivers": receivers,
        "faces": {name: value[0] for name, value in fields.items()},
        "circuit": geometry,
        "ordinary_replay": terminal_reference(
            topology, original, tuple(receivers.values())
        ),
        "independent_ranges": clocks,
        "appointments": STOPS,
        "field_step": STEP,
        "meter_error": ERROR,
        "erase_below": THRESHOLD,
        "starts_per_work_bank": STARTS,
        "local_meter_calibration": meter_calibration(),
        "local_work_trials": results,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    data = json.loads(
        json.dumps(acquire(), allow_nan=False),
        parse_float=lambda x: round(float(x), 12),
    )
    if args.write:
        OUT.write_text(json.dumps(data, separators=(",", ":")) + "\n")
    elif json.loads(OUT.read_text()) != data:
        raise SystemExit("The local pickup comparison differs from its saved receipt")
    for endpoint, tests in data["local_work_trials"].items():
        print(endpoint, {k: v["first_local_key_step"] for k, v in tests.items()})


if __name__ == "__main__":
    main()
