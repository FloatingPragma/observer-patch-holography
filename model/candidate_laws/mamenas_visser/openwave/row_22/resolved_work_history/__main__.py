"""Compare independent and common batteries on a fixed archived pair."""

import argparse
import gzip
from itertools import product
import json
from pathlib import Path

import numpy as np

from ...observer_atlas.smart_batch.records import counts, digest, radius
from ..held_drive_work import __main__ as common
from ..held_work import __main__ as hold
from ..interacting_link import measure as link
from ..interacting_link import transported_discharge as transport
from ..ranged_extraction import __main__ as ranged

HERE = Path(__file__).resolve().parent
RECEIPT = HERE / "records.json"
SEEDS = (221903, 221909)
WAITS = (0, 128, 512)
STARTS = 2**42
LEVELS = 5
READY = 2
TOL = 3e-12
PI3 = np.exp(2j * np.pi / 3)
BRANCHES = ((0, 1), (1, 0))
PLATE = np.diag([1, PI3, PI3**2])
CENTER = PI3 * np.eye(3)


def lift(turn):
    """One independently prepared battery pays its own material rotation."""
    energies = np.add.outer(np.arange(3), np.arange(LEVELS)).ravel()
    lifted = np.eye(3 * LEVELS, dtype=complex)
    for energy in range(energies.max() + 1):
        address = np.flatnonzero(energies == energy)
        if len(address) == 3:
            np.testing.assert_array_equal(address // LEVELS, np.arange(3))
            lifted[np.ix_(address, address)] = turn
    np.testing.assert_allclose(lifted * energies, energies[:, None] * lifted, atol=TOL)
    np.testing.assert_allclose(
        lifted.conj().T @ lifted, np.eye(len(energies)), atol=TOL
    )
    return lifted


def drive_population(drive, material):
    joint = np.zeros((3, LEVELS, 3, LEVELS, material.shape[1]), dtype=complex)
    joint[:, READY, :, READY] = material.reshape(3, 3, -1)
    advanced = drive @ joint.reshape(9 * LEVELS**2, -1)
    return joint, advanced.reshape(joint.shape)


def common_law(left, right, source):
    joint = np.zeros((9, common.LEVELS, source.shape[1]), dtype=complex)
    joint[:, common.BATTERY_START] = source
    advanced = common.lift(np.kron(left, right)) @ joint.reshape(9 * common.LEVELS, -1)
    law = np.sum(abs(advanced.reshape(joint.shape)) ** 2, axis=-1)
    return law.reshape(3, 3, common.LEVELS)


def to_common_bins(law):
    total = np.zeros((3, 3, common.LEVELS))
    for i, a, j, b in np.argwhere(law > 1e-18):
        cold_and_residual = i + j
        debit = 2 * READY - a - b
        assert debit == cold_and_residual - 1
        total[i, j, common.BATTERY_START - debit] += law[i, a, j, b]
    return total


def ready_density(wave):
    ready = wave[:, READY, :, READY].reshape(9, -1)
    kept = ready[[1, 3]]
    rejected = np.delete(ready, [1, 3], axis=0)
    np.testing.assert_allclose(rejected, 0, atol=TOL)
    return kept @ kept.conj().T


def copied_return(drive, advanced):
    density = np.zeros((2, 2), dtype=complex)
    for a, b in product(range(LEVELS), repeat=2):
        selected = np.zeros_like(advanced)
        selected[:, a, :, b] = advanced[:, a, :, b]
        returned = drive.conj().T @ selected.reshape(drive.shape[0], -1)
        density += ready_density(returned.reshape(advanced.shape))
    return density


def phase_law(density):
    ready = float(density.trace().real)
    x, y = density[1, 0].real, density[1, 0].imag
    # A failed ready test remains an outcome on both detector banks.
    return np.array(
        [
            [1 - ready, ready / 2 + x, ready / 2 - x],
            [1 - ready, ready / 2 + y, ready / 2 - y],
        ]
    )


def branch_histograms(drive):
    histograms = []
    for i, j in BRANCHES:
        line = np.eye(9)[:, 3 * i + j, None]
        _, advanced = drive_population(drive, line)
        p = np.sum(abs(advanced) ** 2, axis=-1)
        for m, a, n, b in np.argwhere(p > 1e-18):
            assert i + READY == m + a and j + READY == n + b
        histograms.append(p.sum(axis=(0, 2)))
    return np.array(histograms)


def geometry(left, right, pair):
    a, b = lift(left), lift(right)
    drive = np.kron(a, b)
    histories = branch_histograms(drive)
    ready_probability = float(np.sum(histories**2) / 2)
    overlap = float(np.sum(histories[0] * histories[1]))
    phase_visibility = overlap / ready_probability
    preparations = {
        "forward": PLATE @ pair[..., 0],
        "reverse": PLATE.conj().T @ pair[..., 0],
        "copied": pair * np.eye(3)[None, :, :],
        "blank": pair,
        "scalar": CENTER @ pair[..., 0],
    }
    laws = {}
    common_cost, separate_cost = [], []
    for name, prepared in preparations.items():
        launch = prepared.reshape(9, -1)
        initial, advanced = drive_population(drive, launch)
        reversed_unread = (
            drive.conj().T @ advanced.reshape(drive.shape[0], -1)
        ).reshape(initial.shape)
        np.testing.assert_allclose(initial, reversed_unread, atol=TOL)
        retained = ready_density(reversed_unread)
        recorded = copied_return(drive, advanced)
        separate = np.sum(abs(advanced) ** 2, axis=-1)
        combined = common_law(left, right, launch)
        collapsed = to_common_bins(separate)
        if name == "copied":
            np.testing.assert_allclose(collapsed, combined, atol=TOL)
        else:
            independent = np.diag(np.sum(histories**2, axis=(1, 2)) / 2).astype(complex)
            independent[1, 0] = retained[1, 0] * overlap
            independent[0, 1] = independent[1, 0].conjugate()
            np.testing.assert_allclose(recorded, independent, atol=TOL)
        ready_axes = phase_law(retained)
        copied_axes = phase_law(recorded)
        for law in (ready_axes, copied_axes):
            np.testing.assert_allclose(law.sum(axis=1), 1, atol=TOL)
        i, a_levels, j, b_levels = np.indices(separate.shape)
        debit = [float(np.sum(separate * (READY - x))) for x in (a_levels, b_levels)]
        common_levels = np.indices(combined.shape)[2]
        mean_common = float(np.sum(combined * (common.BATTERY_START - common_levels)))
        np.testing.assert_allclose(sum(debit), mean_common, atol=TOL)
        common_cost.append(mean_common)
        separate_cost.append(debit)
        laws[name] = {
            "common_battery": combined,
            "separate_batteries": separate,
            "unread_echo": ready_axes,
            "copied_echo": copied_axes,
        }
    for prepared in ("forward", "reverse"):
        np.testing.assert_allclose(
            laws[prepared]["separate_batteries"],
            laws["copied"]["separate_batteries"],
            atol=TOL,
        )
    for name, blank_readout in laws["blank"].items():
        np.testing.assert_allclose(laws["scalar"][name], blank_readout, atol=TOL)
    np.testing.assert_allclose(common_cost, common_cost[0], atol=TOL)
    np.testing.assert_allclose(
        separate_cost,
        np.broadcast_to(separate_cost[0], (len(preparations), 2)),
        atol=TOL,
    )
    return {
        "history_laws": histories,
        "copy_return_probability": ready_probability,
        "ready_phase_visibility": phase_visibility,
        "separate_mean_debit_rungs": separate_cost[0],
        "common_mean_debit_rungs": common_cost[0],
        "joint_matter_total_variation_common_forward_minus_reverse": float(
            np.sum(
                abs(
                    laws["forward"]["common_battery"]
                    - laws["reverse"]["common_battery"]
                )
            )
            / 2
        ),
        "joint_matter_total_variation_common_forward_minus_copy": float(
            np.sum(
                abs(
                    laws["forward"]["common_battery"] - laws["copied"]["common_battery"]
                )
            )
            / 2
        ),
    }, laws


def observe(rng, p, enroll):
    enrolled = counts(rng, enroll, STARTS)
    n = int(enrolled[5:].sum())
    assert n > 0
    p = np.asarray(p)
    if p.ndim == 2 and p.shape == (2, 3):
        tallies = np.array([counts(rng, line, n) for line in p])
        assert np.all(tallies.sum(axis=1) == n)
    else:
        tallies = counts(rng, p, n)
        assert tallies.sum() == n
    np.testing.assert_allclose(tallies / n, p, atol=radius(n), rtol=0)
    return {
        "commissioning_counts": enrolled.tolist(),
        "accepted": n,
        "counts": tallies.tolist(),
    }


def visibility_calibration(histories, errors):
    low = [np.clip(x - e, 0, 1) for x, e in zip(histories, errors, strict=True)]
    high = [np.clip(x + e, 0, 1) for x, e in zip(histories, errors, strict=True)]
    overlap_low, overlap_high = [
        max(0, float(np.sum(v[0] * v[1]))) for v in (low, high)
    ]
    denominator_low, denominator_high = [
        float(np.sum(np.array(v) ** 2)) / 2 for v in (low, high)
    ]
    return [overlap_low / denominator_high, min(1, overlap_high / denominator_low)]


def panel(pair, left, right, enroll, index):
    theory, laws = geometry(left, right, pair)
    observed = []
    history_laws = theory.pop("history_laws")
    for seed in SEEDS:
        rng = np.random.default_rng([seed, index])
        calibration = [observe(rng, p, enroll) for p in history_laws]
        histories = [
            np.asarray(record["counts"]) / record["accepted"] for record in calibration
        ]
        expected_v = visibility_calibration(
            histories, [radius(record["accepted"]) for record in calibration]
        )
        assert (
            expected_v[0] - TOL
            <= theory["ready_phase_visibility"]
            <= expected_v[1] + TOL
        )
        arms = {
            phase: {name: observe(rng, p, enroll) for name, p in readings.items()}
            for phase, readings in laws.items()
        }
        observed.append(
            {
                "sharp_input_work_histories": calibration,
                "visibility_from_calibrated_histories": expected_v,
                "arms": arms,
            }
        )
    return {"predicted": theory, "stations": observed}


def run():
    source, settings, frames, _, _ = link.route.booking_records()
    dial, gap, gateway, meter, preparation = link.clock_and_bookings(source, settings)
    _, _, admission = link.enrolled_link(preparation)
    ray = link.booking(np.outer(link.I3[0], link.I3[1]), (0, 1), -1, preparation[-1])
    pair = ray[..., None] / np.sqrt(admission)
    transport.verify_herald(pair, gateway, meter)
    _, home, near, far, start, move_book = ranged.enrolled_graph(source)
    ranged.certify_move((near[1], far[1]))
    archive = link.route.archive.RECEIPT
    by_owner = {
        int(row["owner"]): row
        for row in json.loads(gzip.decompress(archive.read_bytes()))["excerpts"]
    }
    placements = {}
    for i, (name, site) in enumerate((("near", near), ("far", far))):
        first, _ = hold.endpoint_turns(by_owner[site[0]], site[1], dial, start)
        second, _ = hold.endpoint_turns(by_owner[home[0]], home[1], dial, start)
        enroll = hold.prefix(
            source, settings, frames, dial, 1 if i == 0 else 1 - 0.5**ranged.CAP
        )
        placements[name] = {
            "keyed_half_return_offers": i + 2,
            "endpoints": [site, home],
            "holds": {
                str(wait): panel(
                    pair, first[wait], second[wait], enroll, 100 * i + wait
                )
                for wait in WAITS
            },
        }
        active = [
            placements[name]["holds"][str(wait)]["predicted"] for wait in WAITS if wait
        ]
        assert all(x["ready_phase_visibility"] < 1 for x in active)
    control, _ = geometry(np.eye(3)[[1, 0, 2]], np.eye(3), pair)
    np.testing.assert_allclose(control["ready_phase_visibility"], 0, atol=TOL)
    control.pop("history_laws")
    for plate in (PLATE, CENTER):
        np.testing.assert_allclose(plate @ plate @ plate, np.eye(3), atol=TOL)
        np.testing.assert_allclose(np.linalg.det(plate), 1, atol=TOL)
    clocks = []
    for seed in SEEDS:
        rng = np.random.default_rng([seed, 33])
        records = {
            name: link.reset.clock(rng, gap) for name in ("left", "right", "common")
        }
        phases = {
            name: [
                link.reset.clock(rng, float(np.angle(entry)))
                for entry in plate.diagonal()
            ]
            for name, plate in (
                ("forward", PLATE),
                ("reverse", PLATE.conj().T),
                ("scalar", CENTER),
            )
        }
        clocks.append(
            {
                "independent_battery_clocks": records,
                "phase_plate_rung_comparisons": phases,
            }
        )
    return {
        "protocol_sha256": digest(HERE / "DESIGN.md"),
        "archive_sha256": digest(archive),
        "ranged_source_sha256": digest(ranged.RECEIPT),
        "previous_work_sha256": digest(common.RECEIPT),
        "start_sweep": start,
        "placement_booking": move_book,
        "starts_per_station_and_setting": STARTS,
        "station_seeds": SEEDS,
        "clock_calibration": clocks,
        "placements": placements,
        "disjoint_swap_control": control,
        "common_count_axes": ["left_matter", "right_matter", "battery"],
        "separate_count_axes": [
            "left_matter",
            "left_battery",
            "right_matter",
            "right_battery",
        ],
        "echo_count_axes": ["quadrature_x_or_y", "failure_bright_dark"],
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    payload = json.dumps(run(), separators=(",", ":"), allow_nan=False) + "\n"
    if args.write:
        RECEIPT.write_text(payload)
    elif RECEIPT.read_text() != payload:
        raise ValueError("Separate work history differs from its receipt")
    print("Both archive placements passed the separate battery and echo checks.")


if __name__ == "__main__":
    main()
