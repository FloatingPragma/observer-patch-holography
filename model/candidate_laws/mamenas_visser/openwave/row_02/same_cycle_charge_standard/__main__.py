"""Reconstruct source charging work from an independently read reservoir ledger."""

import argparse
import gzip
import json
from pathlib import Path

import numpy as np

from ...observer_atlas.smart_batch.records import counts, digest
from ..charge_sector_floor import __main__ as cold
from ..closed_return_cycle import __main__ as cycle

HERE = Path(__file__).parent
RECEIPT = HERE / "records.json.gz"
SEEDS = (534193, 534197)
PRICES = {
    "linear": (0, 1, 2),
    "nonlinear": (0, 1, 3),
}
MODES = {
    "linear": ("linear", 0, 0),
    "additive_source": ("linear", 1, 0),
    "nonlinear_reference": ("nonlinear", 0, 0),
    "connected_source": ("linear", 0, 1),
}


def reference_pulse(rng, rungs, population):
    """A separate lender takes one mark and supplies a reversible work record."""
    increment = rungs[population] - rungs[population - 1]
    initial = (population, 2 - population, 0)
    terminal = (population - 1, 3 - population, increment)
    # The two cold-reference preparations and their pointer readings
    # are exact basis columns of the supplied charge-preserving pulse.
    assert sum(initial[:2]) == sum(terminal[:2]) == 2
    pulse = np.array([[0, 1], [1, 0]])
    forward = counts(rng, np.abs(pulse[:, 0]) ** 2, cold.SHOTS)
    reverse = counts(rng, np.abs(pulse.T[:, 1]) ** 2, cold.SHOTS)
    np.testing.assert_array_equal(pulse.T @ pulse, np.eye(2))
    return {
        "charge_and_rung_records": [initial, terminal],
        "forward_hits": forward.tolist(),
        "refund_hits": reverse.tolist(),
    }


def calibration(rng, rails, generator):
    clock = cold.clock_bank(rng, rails, generator)
    estimates = {
        "marked_work_rung": clock[1]["estimate"],
        "marked_work_rung_radius": clock[1]["radius"],
        "booked_source_cold_placement": clock[0]["estimate"] - clock[1]["estimate"],
        "booked_source_cold_placement_radius": clock[0]["radius"] + clock[1]["radius"],
    }
    references = {}
    for name, rungs in PRICES.items():
        rows = [reference_pulse(rng, rungs, n) for n in (1, 2)]
        observed_release = [0]
        for row in reversed(rows):
            assert row["forward_hits"][1] == row["refund_hits"][0] == cold.SHOTS
            observed_release.append(
                observed_release[-1] + row["charge_and_rung_records"][1][-1]
            )
        references[name] = {
            "separate_reference_transitions": rows,
            "withdrawal_rungs_by_population_left": observed_release[::-1],
        }
    return {
        "work_and_cold_clocks": clock,
        "estimates": estimates,
        "references": references,
    }


def gauge_sweep(source, rungs, initial):
    left = np.arange(initial + 1)
    withdrawn = initial - left
    observed = source * withdrawn + rungs[left] - rungs[initial]
    controls = []
    for offset in (-5.25, 0, 2.5):
        reference = rungs + offset * np.arange(len(rungs))
        shifted = (source + offset) * withdrawn + reference[left] - reference[initial]
        np.testing.assert_allclose(shifted, observed, atol=cycle.split.TOL, rtol=0)
        # Between distinct inventory preparations a terminal-only reading
        # changes by offset times the total charge, irrespective of loading.
        absolute = source * withdrawn + rungs[left]
        shifted_absolute = (source + offset) * withdrawn + reference[left]
        np.testing.assert_allclose(
            shifted_absolute - absolute, offset * initial, atol=cycle.split.TOL, rtol=0
        )
        controls.append(
            {
                "added_per_mark": offset,
                "terminal_only_energy_shift": offset * initial,
                "transition_shift": (shifted - observed).round(12).tolist(),
            }
        )
    return controls


def read_meter(rng, readings, keep, weight, limit):
    exact = np.average(readings[keep], weights=weight[keep])
    hits, value, error = cycle.meter(rng, exact, limit)
    assert abs(value - exact) <= error
    return {"hits": hits, "reading": float(value), "radius": error}


def make_lot(rng, tape, paths, fields, loop, reference, params, calibrated):
    rungs, native_gap, cold_placement, additive, paired = params
    rows = np.array(tape["coupled_counts"])
    a, b, offers, reverse, forced_hops, frequency = rows.T
    withdrawn = (a > 0).astype(int) + (b > 0)
    n_left = 2 - withdrawn
    enabled = np.asarray(tape["requested_loads"])
    end = np.array([len(path) - 1 for path in paths])
    arrived = np.all(rows[:, :2] == np.where(enabled, end, 0), axis=1)
    assert frequency[arrived].sum() == tape["observed_arrival_count"]
    loaded = (a == end[0]).astype(int) + (b == end[1])
    pair = (a == end[0]) & (b == end[1])
    signed_field = fields[0][a] + fields[1][b] + pair[:, None] * loop
    electric = np.einsum("ij,ij->i", signed_field, signed_field) / 2
    reference_release = native_gap * (rungs[2] - rungs[n_left])
    source_cost = cold_placement * loaded + native_gap * (
        additive * loaded + paired * pair
    )
    before = cycle.BEFORE + cycle.OFFER * offers
    after = cycle.AFTER + cycle.OFFER * reverse + cycle.FORCED * forced_hops
    forward = before + source_cost + electric - reference_release
    backward = after - source_cost - electric + reference_release
    np.testing.assert_allclose(
        forward + backward, before + after, atol=cycle.split.TOL, rtol=0
    )
    for offset in (-5.25, 2.5):
        np.testing.assert_allclose(
            source_cost + offset * withdrawn - (reference_release + offset * withdrawn),
            source_cost - reference_release,
            atol=cycle.split.TOL,
            rtol=0,
        )
    meters = {
        "to_cut": (forward, 64),
        "from_cut": (backward, 64),
        "opening_and_offers": (before, 2),
        "reverse_and_reset": (after, 2),
        "electric": (electric, 64),
        "reference_work_on_cycle": (reference_release, 2),
        "net_cycle": (before + after, 2),
    }
    cohorts = {"arrived": arrived, **{str(n): n_left == n for n in range(3)}}
    output = {}
    for name, keep in cohorts.items():
        if not keep.any():
            continue
        sample = {
            key: read_meter(rng, data, keep, frequency, limit)
            for key, (data, limit) in meters.items()
        }
        calibrated_rungs = np.asarray(reference["withdrawal_rungs_by_population_left"])[
            n_left[keep]
        ]
        mean_rungs = np.average(calibrated_rungs, weights=frequency[keep])
        ref_point = mean_rungs * calibrated["marked_work_rung"]
        ref_error = mean_rungs * calibrated["marked_work_rung_radius"]
        measured_ref = sample["reference_work_on_cycle"]
        assert (
            abs(measured_ref["reading"] - ref_point)
            <= measured_ref["radius"] + ref_error
        )
        mean_load = np.average(loaded[keep], weights=frequency[keep])
        mean_debit = np.average(
            (additive * loaded + paired * pair)[keep], weights=frequency[keep]
        )
        forecast = (
            mean_load * calibrated["booked_source_cold_placement"]
            + mean_debit * calibrated["marked_work_rung"]
        )
        forecasting_error = (
            mean_load * calibrated["booked_source_cold_placement_radius"]
            + mean_debit * calibrated["marked_work_rung_radius"]
        )
        estimates = {}
        comparisons = (
            ("forward", (("to_cut", 1), ("opening_and_offers", -1), ("electric", -1))),
            ("refund", (("reverse_and_reset", 1), ("from_cut", -1), ("electric", -1))),
        )
        for orientation, terms in comparisons:
            raw = sum(sign * sample[key]["reading"] for key, sign in terms)
            error = sum(sample[key]["radius"] for key, _ in terms)
            restored = raw + ref_point
            assert (
                abs(restored - np.average(source_cost[keep], weights=frequency[keep]))
                <= error + ref_error
            )
            assert abs(restored - forecast) <= error + ref_error + forecasting_error
            estimates[orientation] = {
                "relative_to_reference": raw,
                "raw_radius": error,
                "source_in_reference_units": restored,
                "radius": error + ref_error,
            }
        output[name] = {
            "population_to_cut": int(frequency[keep].sum()),
            "resolved_within_population": int(frequency[keep & arrived].sum()),
            "independent_reference_quote": {
                "rungs": mean_rungs,
                "work": ref_point,
                "radius": ref_error,
            },
            "counts": sample,
            "works": estimates,
        }
    held = (
        fields[0][end[0] if enabled[0] else 0] + fields[1][end[1] if enabled[1] else 0]
    )
    if enabled.all():
        held = held + loop
    hits, measured, radius = cycle.meter(rng, held, 1)
    energy_forecast = measured @ measured / 2
    field_error = radius * np.abs(measured).sum() + len(measured) * radius**2 / 2
    independent = output["arrived"]["counts"]["electric"]
    assert (
        abs(energy_forecast - independent["reading"])
        <= field_error + independent["radius"]
    )
    return {
        "populations_and_work_banks": output,
        "held_signed_field_hits": hits,
        "field_forecast": float(energy_forecast),
        "field_forecast_radius": float(field_error),
    }


def connected(lots, direction, mark_rung):
    raw, sampling_error, coefficient = 0, 0, 0
    for key, sign in (("00", 1), ("10", -1), ("01", -1), ("11", 1)):
        lot = lots[key]["populations_and_work_banks"]["arrived"]
        work = lot["works"][direction]
        raw += sign * work["relative_to_reference"]
        sampling_error += work["raw_radius"]
        coefficient += sign * lot["independent_reference_quote"]["rungs"]
    # Use the same calibrated clock in all four terms. Its counting
    # error only multiplies the connected coefficient of that clock.
    correction = coefficient * mark_rung["marked_work_rung"]
    return {
        "raw_connected": raw,
        "raw_radius": sampling_error,
        "reference_connected_coefficient": coefficient,
        "source_connected": raw + correction,
        "source_radius": sampling_error
        + abs(coefficient) * mark_rung["marked_work_rung_radius"],
    }


def acquire(archive):
    boundary, neighbors, paths, addresses, _, loop = cycle.enroll(archive)
    fields = cycle.booked_fields(boundary, neighbors, paths, loop)
    rails, generator, _, _, _, _ = cold.apparatus()
    source_gap = rails[0][1] - rails[1][1]
    work_gap = rails[1][1]
    original = json.loads(gzip.decompress(cycle.RECEIPT.read_bytes()))
    stations = []
    for seed, station in zip(SEEDS, original["stations"], strict=True):
        rng = np.random.default_rng(seed)
        route_rng = np.random.default_rng(station["seeds"][0])
        tapes = {
            name: cycle.observed_cycle(route_rng, paths, enabled)
            for name, enabled in cycle.LOTS.items()
        }
        assert json.loads(json.dumps(tapes)) == station["complete_observer_route_tape"]
        reference = calibration(rng, rails, generator)
        settings = {}
        for mode, (ref, additive, paired) in MODES.items():
            rungs = np.asarray(PRICES[ref])
            params = (rungs, work_gap, source_gap, additive, paired)
            lots = {
                name: make_lot(
                    rng,
                    tape,
                    paths,
                    fields,
                    loop,
                    reference["references"][ref],
                    params,
                    reference["estimates"],
                )
                for name, tape in tapes.items()
            }
            differences = {
                direction: connected(lots, direction, reference["estimates"])
                for direction in ("forward", "refund")
            }
            for bank in differences.values():
                assert (
                    abs(bank["source_connected"] - paired * work_gap)
                    <= bank["source_radius"]
                )
                raw_expected = (paired + rungs[2] - 2 * rungs[1] + rungs[0]) * work_gap
                assert abs(bank["raw_connected"] - raw_expected) <= bank["raw_radius"]
            settings[mode] = {"lots": lots, "connected": differences}
        for name in ("10", "01"):
            for leg in ("forward", "refund"):
                plain = settings["linear"]["lots"][name]["populations_and_work_banks"][
                    "arrived"
                ]["works"][leg]
                added = settings["additive_source"]["lots"][name][
                    "populations_and_work_banks"
                ]["arrived"]["works"][leg]
                # Equal reference terms cancel exactly in the controlled difference.
                shift = added["relative_to_reference"] - plain["relative_to_reference"]
                assert (
                    abs(shift - work_gap) <= added["raw_radius"] + plain["raw_radius"]
                )
        stations.append(
            {
                "seed": seed,
                "operating_calibration": reference,
                "cross_inventory_shift": {
                    str(n): gauge_sweep(
                        source_gap, np.asarray(PRICES["nonlinear"]) * work_gap, n
                    )
                    for n in range(3)
                },
                "settings": settings,
            }
        )
    return {
        "design_sha256": digest(HERE / "DESIGN.md"),
        "closed_cycle_sha256": digest(cycle.RECEIPT),
        "cold_floor_sha256": digest(cold.RECEIPT),
        "resolved_paths": [[addresses[vertex] for vertex in path] for path in paths],
        "stations": stations,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", type=Path)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    if args.write and not args.archive:
        parser.error("--write requires the archived sphere")
    data = acquire(args.archive)
    payload = (json.dumps(data, separators=(",", ":"), allow_nan=False) + "\n").encode()
    if args.write:
        RECEIPT.write_bytes(gzip.compress(payload, mtime=0))
    elif gzip.decompress(RECEIPT.read_bytes()) != payload:
        raise SystemExit("Reservoir replay differs from the receipt")
    for lab in data["stations"]:
        for name, row in lab["settings"].items():
            print(name, row["connected"])


if __name__ == "__main__":
    main()
