"""Measure the rotational scalar and an independent marked-material Ramsey response."""

import argparse
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from .. import photon_routes_replay as route
from ..equal_clock_scalar.__main__ import load_pair
from ..vertex_or_transient.__main__ import verify
from ...lepton_search.spectator_work_meter import enrolled, lab


HERE = Path(__file__).resolve().parent
AXES = np.eye(3)
CYCLIC_AXES = np.array([np.roll(AXES, n, axis=0) for n in range(3)])
TOL = 2e-12


def enrolled_pairs():
    first_owners, first_words, _, digest = enrolled()
    assert digest == "82048bf2383541c9ea2b4b1f80f68bf362855e68035678454c42042dff9e7c3c"
    source = json.loads(route.SOURCE.read_bytes())
    previous_second = json.loads(
        (HERE.parent / "equal_clock_scalar" / "design.json").read_bytes()
    )
    second_records, second_owners, second_words, second_slots = load_pair(
        previous_second
    )
    capture = json.loads(lab.RECEIPT.read_bytes())
    raw = {name: bytes.fromhex(value) for name, value in capture["capture"].items()}
    dates = {int(key.removeprefix("sign")) for key in raw if key.startswith("sign")}
    dates |= {int(key.removeprefix("click")) for key in raw if key.startswith("click")}
    first_records = {
        t: (
            np.frombuffer(raw[f"sign{t}"], "u1").reshape(2, 33)
            if f"sign{t}" in raw
            else None,
            np.frombuffer(raw[f"click{t}"], "<u2").reshape(2, 2)
            if f"click{t}" in raw
            else None,
        )
        for t in sorted(dates)
    }
    assert capture["uri"] == source["s3_uri"]
    assert capture["etag"] == source["etag"]
    yield (
        lab.ROWS,
        lab.PORTS,
        (8, 9),
        (2, 10),
        4,
        first_owners,
        first_words,
        (1, 1),
        first_records,
        digest,
    )
    yield (
        tuple(previous_second["rows"]),
        tuple(previous_second["ports"]),
        tuple(previous_second["parked_source_seam"]),
        tuple(previous_second["receiving_scalar_seam"]),
        previous_second["receiver_clock_port"],
        second_owners,
        second_words,
        second_slots,
        second_records,
        sha256(route.SOURCE.read_bytes()).hexdigest(),
    )


def ramsey(turn, stock):
    return (1 - np.einsum("...i,ij,...j->...", stock, turn, stock)) / 2


def scalar_phase(left, right):
    """A controlled pi-phase on the normalized trace line, on prepared copies."""
    pair = np.einsum("...i,...j->...ij", left, right)
    trace_axis = AXES / np.sqrt(3)
    marked = np.einsum("ij,...ij->...", trace_axis, pair)
    turned = pair - 2 * marked[..., None, None] * trace_axis
    return (1 - np.sum(pair * turned, axis=(-1, -2))) / 2


def calibrate(turn):
    _, _, directions = np.linalg.svd(turn - AXES)
    axis, transverse = directions[-1], directions[0]
    axial = float(ramsey(turn, axis))
    plane = float(ramsey(turn, transverse))
    np.testing.assert_allclose(turn @ axis, axis, atol=TOL, rtol=0)
    np.testing.assert_allclose(turn.T @ turn, AXES, atol=TOL, rtol=0)
    assert abs(axial) < TOL < plane
    return axial, plane, axis, transverse


def observe(p, exposures, pair_stocks, turn, calibration):
    left, right = np.moveaxis(pair_stocks, -2, 0)
    matter = ramsey(turn, right)
    phase = scalar_phase(left, right)
    reference = (1 - 2 * p) / 3
    np.testing.assert_allclose(phase, reference, atol=TOL, rtol=0)

    axial, plane, axis, transverse = calibration
    frame = np.stack((axis, transverse, np.cross(axis, transverse)), axis=1)
    twirled = []
    for chart in CYCLIC_AXES:
        rotate = frame @ chart @ frame.T
        a = left @ rotate.T
        b = right @ rotate.T
        np.testing.assert_allclose(scalar_phase(a, b), phase, atol=TOL, rtol=0)
        twirled.append(ramsey(turn, b))
    mean = np.mean(twirled, axis=0)
    np.testing.assert_allclose(
        (mean - axial) / (plane - axial), 2 / 3, atol=TOL, rtol=0
    )

    # At any fixed ordinary scalar value the material probe retains its full
    # calibrated range. Preserve the pair's oriented overlap at either pole.
    overlap = float(left[0, 0] @ right[0, 0])
    perpendicular = np.sqrt(max(0, 1 - overlap**2))
    ranges = []
    for v, w in ((axis, transverse), (transverse, axis)):
        a = overlap * v + perpendicular * w
        ranges.append([float(scalar_phase(a, v)), float(ramsey(turn, v))])
    np.testing.assert_allclose(
        ranges,
        [[float(phase[0, 0]), axial], [float(phase[0, 0]), plane]],
        atol=TOL,
        rtol=0,
    )
    return np.stack((p, phase, matter, mean), axis=-1), {
        "source_sweep": int(exposures[0, 0]),
        "receiver_sweep": int(exposures[0, 1]),
        "trace_scalar_on_both_preparations": round(float(phase[0, 0]), 12),
        "normalized_material_clocks_on_both_preparations": [0, 1],
    }


def replay(pair, design, *, read=observe):
    (
        rows,
        ports,
        omitted_seam,
        observed_seam,
        clock,
        owners,
        words,
        slots,
        records,
        digest,
    ) = pair
    source, peer = ports
    targets = route.law.LABELLING
    omitted = targets.index(omitted_seam)
    observed = targets.index(observed_seam)
    sectors = (words[:, None] >> np.arange(12)) & 1
    assert clock not in observed_seam
    assert sectors[0, source] == 1 and all(
        sectors[1, port] == 1 for port in observed_seam
    )
    turns = np.array([route.rotation_bank(*edge) for edge in targets])
    link = route.rotation_bank(*ports)
    meter = link[4, 1]
    calibration = calibrate(meter)
    draw = route.sim.wide_draws(202)
    starts = design["source_sweeps"]
    horizon = design["next_appointments_per_source"]
    assert min(np.diff(starts)) > horizon and starts[-1] + horizon <= 1000
    local = np.zeros((4, 2, 12, 3))
    local[..., 0] = 1
    clocks = np.zeros((2, 4), dtype=int)
    start, eligible, pair_stocks, scalar = None, [], [], []
    for sweep in range(1, 1001):
        date = sweep - 1
        if sweep in starts:
            local[1:] = local[0]
            clocks.fill(0)
            start = sweep
        elapsed = sweep - start if start is not None else -1
        archive = np.empty((2, 30), dtype="u1")
        for seam in range(30) if date % 2 == 0 else range(29, -1, -1):
            p, q = targets[seam]
            overlap = (local[:, :, p] * local[:, :, q]).sum(axis=-1)
            probability = np.clip(
                (1 - (sectors[:, p] == sectors[:, q]) * overlap**2) / 2, 0, 1
            )
            bits = (
                draw(date, route.sim.INTERNAL, seam, owners, 8) < probability[..., None]
            )
            count = bits.sum(axis=-1)
            archive[:, seam] = np.packbits(bits[0], axis=-1, bitorder="little").ravel()
            if 0 < elapsed <= horizon:
                if seam == observed:
                    np.testing.assert_array_equal(probability[2, 1], probability[3, 1])
                    np.testing.assert_array_equal(bits[2, 1], bits[3, 1])
                    if np.array_equal(clocks[0], clocks[1]):
                        eligible.append([start, sweep])
                        pair_stocks.append(
                            local[:2, 1][:, [q if p == peer else p, peer]].copy()
                        )
                        scalar.append(probability[:2, 1].copy())
                if clock in (p, q):
                    clocks += np.minimum(count[:2, 1], 4)[:, None] == np.arange(1, 5)
            for site in (p, q):
                previous = local[:, :, site].copy()
                local[:, :, site] = (
                    turns[seam, count, sectors[:, site]] @ previous[..., None]
                )[..., 0]
                if elapsed == 0 and seam == omitted and site == source:
                    local[[1, 3], 0, site] = previous[[1, 3], 0]
        overlap = (local[:, 0, source] * local[:, 1, peer]).sum(axis=-1)
        probability = np.clip((1 - overlap**2) / 2, 0, 1)
        bits = (
            draw(date, route.sim.EXTERNAL, slots[0], owners[:1], 8)[0]
            < probability[:, None]
        )
        gateway = link[bits.sum(axis=-1), 1]
        local[:, 0, source] = (gateway @ local[:, 0, source, :, None])[..., 0]
        local[:2, 1, peer] = (gateway[:2] @ local[:2, 1, peer, :, None])[..., 0]
        if sweep in records:
            postings, terminal = records[sweep]
            if postings is not None:
                np.testing.assert_array_equal(archive, postings[:, :30])
                shared = int(np.packbits(bits[0], bitorder="little")[0])
                np.testing.assert_array_equal(
                    postings[np.arange(2), np.asarray(slots) + 30], [shared, shared]
                )
            if terminal is not None:
                draws = draw(date, route.sim.READER, 0, owners, 24).reshape(2, 2, 12)
                intensity = 1 - local[0, :, :, 0] ** 2
                np.testing.assert_array_equal(
                    (draws < intensity[:, None, :]) @ (1 << np.arange(12)), terminal
                )
    counts, same_scalar = read(
        np.array(scalar), np.array(eligible), np.array(pair_stocks), meter, calibration
    )
    return {
        "source_and_receiver": [
            [row, port] for row, port in zip(rows, ports, strict=True)
        ],
        "old_capture_sha256": digest,
        "archived_distinct_sign_bits": sum(
            item[0] is not None for item in records.values()
        )
        * 61
        * 8,
        "archived_terminal_bits": sum(item[1] is not None for item in records.values())
        * 48,
        "observed_receiver_seam": list(observed_seam),
        "clock_port": clock,
        "all_held_appointments": len(starts) * horizon,
        "same_clock_dates": eligible,
        "material_clock_minus_reference_axial_and_transverse": [
            round(x, 12) for x in calibration[:2]
        ],
        "co_rotated_preparation": same_scalar,
        "blocked_equal_booking_scalar_probability_difference": 0,
    }, counts


def bins(design, results):
    shots = design["readout_shots_per_lab_arm"]
    samplers = [np.random.default_rng(seed) for seed in design["readout_seeds"]]
    calibrators = [np.random.default_rng(seed) for seed in design["calibration_seeds"]]
    family_size = sum(values.size + 8 for _, values in results) * len(samplers)
    radius = np.sqrt(np.log(2 * family_size / 0.01) / (2 * shots))
    receipt = []
    for item, probabilities in results:
        counts = np.stack(
            [rng.binomial(shots, probabilities.clip(0, 1)) for rng in samplers]
        )
        means = counts / shots
        np.testing.assert_array_less(abs(means - probabilities), radius)
        delta_exact = probabilities[:, 1] - probabilities[:, 0]
        deltas = means[:, :, 1] - means[:, :, 0]
        bands = np.where(abs(deltas) > 2 * radius, np.sign(deltas), 0)
        resolved = (bands[0] != 0) & (bands[0] == bands[1])
        reference = np.array(
            item["material_clock_minus_reference_axial_and_transverse"]
        )
        scalar = item["co_rotated_preparation"]["trace_scalar_on_both_preparations"]
        co_rotation = np.stack(
            ([0.5 * (1 - 3 * scalar)] * 2, [scalar] * 2, reference),
            axis=-1,
        )
        calibration_counts = np.stack(
            [rng.binomial(shots, reference.clip(0, 1)) for rng in calibrators]
        )
        control_counts = np.stack(
            [rng.binomial(shots, co_rotation.clip(0, 1)) for rng in calibrators]
        )
        np.testing.assert_array_less(
            abs(calibration_counts / shots - reference), radius
        )
        np.testing.assert_array_less(abs(control_counts / shots - co_rotation), radius)
        observed = (control_counts[:, 1, :] - control_counts[:, 0, :]) / shots
        assert np.all(abs(observed[:, :2]) < 2 * radius)
        assert np.all(observed[:, 2] > 2 * radius)
        item.update(
            {
                "simultaneous_99_arm_difference_half_width": round(
                    float(2 * radius), 12
                ),
                "largest_exact_probability_differences": np.max(
                    abs(delta_exact), axis=0
                )
                .round(12)
                .tolist(),
                "both_labs_resolved_appointments": resolved.sum(axis=0).tolist(),
                "both_labs_resolve_both_trace_phase_and_material": int(
                    (resolved[:, 1] & resolved[:, 2]).sum()
                ),
                "counts_by_lab_appointment_arm_and_instrument": counts.tolist(),
                "calibration_counts_by_lab_and_axis": calibration_counts.tolist(),
                "co_rotated_control_counts_by_lab_axis_and_first_three_instruments": control_counts.tolist(),
                "co_rotated_material_difference_99_lower_bound_by_lab": (
                    observed[:, 2] - 2 * radius
                )
                .round(12)
                .tolist(),
            }
        )
        receipt.append(item)
    return receipt


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    raw = (HERE / "design.json").read_bytes()
    design = json.loads(raw)
    pairs = list(enrolled_pairs())
    assert list(pairs[0][0]) == design["first_gateway"]
    assert list(pairs[1][0]) == design["second_gateway"]
    result = {
        "design_sha256": sha256(raw).hexdigest(),
        "archive_uri": json.loads(route.SOURCE.read_bytes())["s3_uri"],
        "instruments": [
            "native_swap_minus",
            "supplied_trace_phase",
            "marked_gateway_ramsey",
            "averaged_cyclic_ramsey",
        ],
        "paired_gateways": bins(design, [replay(pair, design) for pair in pairs]),
    }
    output = HERE / "receipt.json"
    if args.write:
        output.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
    else:
        verify(json.loads(output.read_bytes()), result)
    for item in result["paired_gateways"]:
        print(
            item["source_and_receiver"],
            len(item["same_clock_dates"]),
            item["both_labs_resolved_appointments"],
        )


if __name__ == "__main__":
    main()
