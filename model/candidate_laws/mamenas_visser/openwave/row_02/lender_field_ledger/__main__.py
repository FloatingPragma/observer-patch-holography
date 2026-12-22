"""Test directed gateway records and independently read a supplied field ledger."""

import argparse
import gzip
import json
from itertools import product
from pathlib import Path

import numpy as np

from ...observer_atlas.smart_batch.records import counts, digest, radius
from ..closed_return_cycle import __main__ as cycle
from ..native_lender_calibration import __main__ as native

HERE = Path(__file__).parent
RECEIPT = HERE / "records.json.gz"
SEEDS = (542441, 542443)
ANGLE = 0.5
TOL = cycle.split.TOL
BIASES = {"standard": [0.25, -0.25], "reversed": [-0.25, 0.25]}


def link_sign_law(stocks, turns, angle, retain, sharp):
    target, lender = stocks
    source = np.zeros((6, 6), complex)
    source[:3, 3:] = np.outer(target, lender)
    coordinate = np.zeros_like(source)
    coordinate[:3, 3:] = 1
    coordinate[3:, :3] = np.exp(1j * angle)
    law = np.zeros((2, 2, 2))
    for first, rotation in enumerate(turns):
        branch = native.after_offer(source, rotation, 1 - 2 * first, retain)
        phased = coordinate * branch
        if sharp:
            copied = np.zeros_like(phased)
            copied[:3, 3:] = phased[:3, 3:]
            alternatives = [copied, phased - copied]
        else:
            alternatives = [phased]
        for stage in alternatives:
            for second, book in enumerate(turns):
                read = native.after_offer(stage, book, 1 - 2 * second, True)
                law[first, second] += [
                    np.linalg.norm(read[:3, 3:]) ** 2,
                    np.linalg.norm(read[3:, :3]) ** 2,
                ]
    np.testing.assert_allclose(law.sum(), 1, atol=TOL, rtol=0)
    return law


def phase_witness(rng, inputs):
    edge, _, stocks = inputs
    _, _, turns, _ = native.apparatus(edge)
    np.testing.assert_array_equal(np.asarray(turns).imag, 0)
    np.testing.assert_equal(np.asarray(stocks).imag, 0)
    witness = {}
    for arm, retain, sharp in (
        ("retained_coherent", True, False),
        ("retained_address", True, True),
        ("ordinary_first", False, False),
    ):
        positive = link_sign_law(stocks, turns, ANGLE, retain, sharp)
        negative = link_sign_law(stocks, turns, -ANGLE, retain, sharp)
        np.testing.assert_array_equal(positive, negative)
        reference = link_sign_law(stocks, turns, 0, retain, sharp)
        difference = np.max(abs(positive - reference))
        if retain and not sharp:
            assert difference > 0.01
        else:
            assert difference <= TOL
        witness[arm] = {
            "unoriented_native_counts": [
                counts(rng, p, native.SHOTS).tolist()
                for p in (positive, negative, reference)
            ],
            "max_native_polarity_difference": float(np.max(abs(positive - negative))),
            "max_native_difference_against_zero": float(difference),
        }
    read = []
    for orientation in (1, -1):
        meter = native.cold.phase_records(rng, np.exp(1j * orientation * ANGLE), 1.0)
        assert meter["signed_gap"] * orientation > meter["gap_radius"]
        read.append(meter)
    witness["independent_handed_quadrature"] = read
    witness["conjugate_control_angle"] = ANGLE
    return witness


def routed_population(lot):
    terminal = np.zeros((3, 3), dtype=np.int64)
    histories = [
        np.array(np.unravel_index(bins, native.SHAPE))
        for bins in lot["retained_bins_by_gateway"]
    ]
    trials = np.asarray(lot["joint_counts"])
    for i, j in product(range(trials.shape[0]), range(trials.shape[1])):
        a = histories[0][1, i] + histories[0][3, i]
        b = histories[1][1, j] + histories[1][3, j]
        terminal[a, b] += trials[i, j]
    assert terminal.sum() == native.SHOTS
    np.testing.assert_array_equal(
        [
            sum(
                terminal[a, b]
                for a, b in product(range(3), repeat=2)
                if 2 - (a > 0) - (b > 0) == n
            )
            for n in range(3)
        ],
        lot["lender_population_at_cut"],
    )
    return terminal


def read_field(rng, vector):
    raw, observed, error = cycle.meter(rng, vector, 2)
    return (
        {"hits": raw, "estimate": observed.tolist(), "radius": error},
        observed,
        error,
    )


def quote(rng, value, limit=4):
    hits, observed, error = cycle.meter(rng, value, limit)
    assert np.max(abs(observed - value)) <= error
    return {"hits": hits, "estimate": np.asarray(observed).tolist(), "radius": error}


def branch(rng, bias, forward, refund):
    # The supplied reversible dilation carries one field unit along a
    # completed transfer. In quarter units the stored field energy is
    # an integer in units of 1/32, independently of the orbital stock.
    initial = np.rint(4 * bias).astype(int)
    middle = initial + 4 * forward
    finish = middle + 4 * refund
    charge_displacements = np.array([forward, refund])
    flux_integer = np.array([initial, middle, finish])
    flux = flux_integer / 4
    energy_levels = flux_integer**2
    work_levels = ((flux_integer[:-1] + flux_integer[1:]) * charge_displacements) * 4
    np.testing.assert_array_equal(work_levels, np.diff(energy_levels, axis=0))
    work = work_levels / 32
    field, reading, error = read_field(rng, flux)
    midpoint_forecast = (reading[:-1] + reading[1:]) / 2 * charge_displacements
    midway = quote(rng, work)
    independent_terminal = quote(rng, energy_levels / 32)
    terminal_read = np.asarray(independent_terminal["estimate"])
    assert np.all(
        abs(midpoint_forecast - midway["estimate"])
        <= midway["radius"] + error * abs(charge_displacements)
    )
    assert np.all(
        abs(np.diff(terminal_read, axis=0) - midway["estimate"])
        <= midway["radius"] + 2 * independent_terminal["radius"]
    )
    net = quote(rng, work.sum(axis=0))
    back_by_start = np.asarray(net["estimate"])
    assert np.all(
        abs(back_by_start - (terminal_read[-1] - terminal_read[0]))
        <= net["radius"] + 2 * independent_terminal["radius"]
    )
    return {
        "native_forward_and_refund": charge_displacements.tolist(),
        "field": field,
        "independent_midpoint_work": midway,
        "terminal_energy": independent_terminal,
        "net": net,
        "midpoint_from_field": midpoint_forecast.tolist(),
    }


def full_lot(rng, population, bias):
    cohort = {}
    for a, b in zip(*np.nonzero(population), strict=True):
        status = np.array([a, b])
        readings = branch(
            rng, bias, (status > 0).astype(int), -(status == 2).astype(int)
        )
        cohort[f"{a}{b}"] = {"starts": int(population[a, b]), **readings}
    mean = {}
    for index, step in enumerate(("loan", "refund")):
        reading = sum(
            row["starts"]
            / native.SHOTS
            * sum(row["independent_midpoint_work"]["estimate"][index])
            for row in cohort.values()
        )
        error = sum(
            row["starts"]
            / native.SHOTS
            * 2
            * row["independent_midpoint_work"]["radius"]
            for row in cohort.values()
        )
        # Two contacts, at most three quarters of a unit in either
        # direction in this instrument. Refusals contribute zero.
        error += 1.5 * radius(native.SHOTS)
        mean[step] = {"work_per_start": reading, "radius": error}
    return {
        "charge_status_and_credited_work": cohort,
        "unfiltered_mean_midpoint_work": mean,
    }


def connected(lots):
    contrast = {}
    for direction in ("loan", "refund"):
        rows = [
            lots[key]["unfiltered_mean_midpoint_work"][direction] for key in cycle.LOTS
        ]
        delta = float(
            np.array([1, -1, -1, 1]) @ np.array([row["work_per_start"] for row in rows])
        )
        error = sum(row["radius"] for row in rows)
        assert abs(delta) <= error
        contrast[direction] = {"work": delta, "radius": error}
    return contrast


def degenerate_control(rng, source):
    edge, _, stocks = source
    params = native.apparatus(edge)
    np.testing.assert_allclose(params[0], np.zeros((6, 6)), atol=TOL, rtol=0)
    law = native.local_law(params, stocks, "retained", True)
    raw = counts(rng, law, native.SHOTS)
    restored = raw[:, 1, :, 1].sum()
    moved = raw[:, 1].sum()
    completed = np.zeros((3, 3), dtype=np.int64)
    completed[:, 0] = [native.SHOTS - moved, moved - restored, restored]
    return {
        "native_signed_counts": raw.tolist(),
        "stays_loans_and_refunds": completed[:, 0].tolist(),
        "supplied_field_work": full_lot(rng, completed, np.array([0.25, 0.0])),
    }


def acquire(archive):
    source = json.loads(gzip.decompress(native.RECEIPT.read_bytes()))
    excerpts, _, inputs = native.enroll(archive, source)
    assert excerpts == source["archive_excerpts"]
    results = []
    for seed, station in zip(SEEDS, source["stations"], strict=True):
        rng = np.random.default_rng(seed)
        witness = [phase_witness(rng, row) for row in inputs]
        sets = {}
        for arm, loads in station["four_lot_native_work"].items():
            populations = {
                label: routed_population(row) for label, row in loads.items()
            }
            for polarity, bias in BIASES.items():
                processed = {
                    label: full_lot(rng, p, np.array(bias))
                    for label, p in populations.items()
                }
                sets[f"{arm}/{polarity}"] = {
                    "lots": processed,
                    "connected_midpoint": connected(processed),
                }
        example = [
            branch(rng, np.array(bias), np.array([1, 0]), np.array([-1, 0]))
            for bias in BIASES.values()
        ]
        standards = np.random.default_rng(seed + 1)
        calibration = {
            "signed_field": quote(standards, np.array([-0.25, 0.0, 0.25]), 2),
            "signed_work": quote(standards, np.array([-0.75, -0.25, 0, 0.25, 0.75])),
        }
        results.append(
            {
                "seed": seed,
                "native_link_sign_witnesses": witness,
                "calibrated_field_cycles": sets,
                "opposite_bias_full_returns": example,
                "independent_calibration_standards": calibration,
                "supplied_only_degenerate_field_control": degenerate_control(
                    standards, inputs[-1]
                ),
            }
        )
    return {
        "design_sha256": digest(HERE / "DESIGN.md"),
        "native_lender_sha256": digest(native.RECEIPT),
        "status_order": [
            "stay_or_not_offered",
            "loan_without_refund",
            "loan_with_refund",
        ],
        "biases": BIASES,
        "stations": results,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", type=Path)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    if args.write and not args.archive:
        parser.error("--write requires the original sphere")
    data = acquire(args.archive)
    payload = (json.dumps(data, separators=(",", ":"), allow_nan=False) + "\n").encode()
    if args.write:
        RECEIPT.write_bytes(gzip.compress(payload, mtime=0))
    elif gzip.decompress(RECEIPT.read_bytes()) != payload:
        raise SystemExit("Gateway field ledger replay differs from its receipt")
    for station in data["stations"]:
        print(
            "Oriented signed link test",
            [
                [row["signed_gap"] for row in witness["independent_handed_quadrature"]]
                for witness in station["native_link_sign_witnesses"]
            ],
        )
        print(
            "Accepted work and refund",
            [
                arm["independent_midpoint_work"]["estimate"]
                for arm in station["opposite_bias_full_returns"]
            ],
        )
        print(
            "Four-load connected midpoint",
            station["calibrated_field_cycles"]["retained/standard"][
                "connected_midpoint"
            ],
        )


if __name__ == "__main__":
    main()
