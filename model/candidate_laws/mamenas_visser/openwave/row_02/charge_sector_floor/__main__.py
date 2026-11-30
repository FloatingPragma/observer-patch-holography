"""Read cold placement work at fixed charge on two authenticated native sources."""

import argparse
import gzip
import json
from pathlib import Path

import numpy as np
from scipy.linalg import expm

from model.candidate_laws.mamenas_visser import candidate as mv

from ...observer_atlas.smart_batch.records import counts, digest, radius
from ..closed_return_cycle import __main__ as cycle
from ..native_cut_calorimetry import __main__ as cut
from ..singleton_removal import measure as removal

HERE = Path(__file__).parent
RECEIPT = HERE / "records.json.gz"
SEEDS = (531227, 531229)
SHOTS = 2**20
TOL = cycle.split.TOL
DWELL = 1.25
PULSE = 2.0
EXCHANGE = np.pi / (2 * PULSE)
EDGE = (0, 1)
IDENTITY = np.eye(6)
MARKED = np.arange(6) >= 3


def enroll(archive):
    _, _, paths, addresses, _, _ = cycle.enroll(archive)
    extracts = json.loads(gzip.decompress(removal.ARCHIVE.read_bytes()))
    sources = {item[0]: item for item in removal.sources(extracts)}
    keys = [f"13/{addresses[path[-1]][0]}/1" for path in paths]
    evidence = json.loads(gzip.decompress(cut.RECEIPT.read_bytes()))
    assert evidence["selected_archive_preparations"] == keys
    return [sources[key] for key in keys]


def apparatus():
    rails, turns = removal.instrument(EDGE, "native")
    gamma, delta = mv.cell_seam_terms(EDGE)
    native = mv.CONTRAST_RANGE[1]
    generator = -mv.THETA * (1j * native * gamma + native**2 * delta)
    blocks = [rail[0] for rail in rails]
    frames = np.zeros((6, 6), complex)
    frames[:3, :3], frames[3:, 3:] = blocks
    clock = expm(-1j * DWELL * generator)
    np.testing.assert_allclose(expm(-1j * generator), turns[1], atol=TOL, rtol=0)
    left = np.kron(frames[:, 3], frames[:, 0])
    right = np.kron(frames[:, 0], frames[:, 3])
    slots = np.column_stack((left, right))
    swap = np.eye(36).reshape(6, 6, 36).swapaxes(0, 1).reshape(36, 36)
    marked_rung = np.where(MARKED, np.arange(6) % 3, 0)
    clear_rung = np.where(~MARKED, np.arange(6) % 3, 0)
    full_frame = np.kron(frames, frames)
    # The separately matched sector rung codes are conserved by every
    # native booked turn and either retained sign branch on the two ports.
    for turn in turns:
        rotated = np.kron(turn, turn)
        for sign in (-1, 1):
            native_branch = rotated @ (np.eye(36) + sign * swap) / 2
            in_frame = full_frame.conj().T @ native_branch @ full_frame
            for rungs in (marked_rung, clear_rung):
                total = (rungs[:, None] + rungs).ravel()
                np.testing.assert_allclose(
                    in_frame * (total[:, None] - total), 0, atol=TOL, rtol=0
                )
            # A retained sign preserves the pair's two cold branches.
            np.testing.assert_allclose(
                native_branch @ slots,
                slots @ (slots.conj().T @ native_branch @ slots),
                atol=TOL,
                rtol=0,
            )
    return rails, generator, clock, slots, turns, swap


def phase_records(rng, relative, duration=DWELL):
    axes = np.asarray([relative.real, relative.imag])
    hits = rng.binomial(SHOTS, np.round((1 + axes) / 2, 13))
    quadrature = 2 * hits / SHOTS - 1
    quadrature_bound = 2 * radius(SHOTS)
    assert np.all(abs(quadrature - axes) <= quadrature_bound)
    result = {
        "quadrature_hits": hits.tolist(),
        "quadrature_radius": quadrature_bound,
        "axis_estimates": quadrature.tolist(),
    }
    length = np.hypot(*quadrature)
    if abs(relative) > 0.5:
        error = np.arcsin(np.sqrt(2) * quadrature_bound / length) / duration
        estimate = np.arctan2(quadrature[1], quadrature[0]) / duration
        assert abs(estimate - np.angle(relative) / duration) <= error
        result.update({"signed_gap": float(estimate), "gap_radius": float(error)})
    else:
        assert length < np.sqrt(2) * quadrature_bound
    return result


def clock_bank(rng, rails, generator):
    clocks = []
    for sector, (eigenbasis, spacing) in enumerate(rails):
        current = slice(3 * sector, 3 * (sector + 1))
        time = 1.0
        gate = (
            eigenbasis.conj().T
            @ expm(-1j * time * generator[current, current])
            @ eigenbasis
        )
        lines = [
            phase_records(rng, a * b.conjugate(), time)
            for a, b in zip(gate.diagonal(), gate.diagonal()[1:])
        ]
        estimates = np.asarray([line["signed_gap"] for line in lines])
        errors = np.asarray([line["gap_radius"] for line in lines])
        assert np.all(abs(estimates - spacing) <= errors)
        clocks.append(
            {
                "lines": lines,
                "estimate": float(estimates.mean()),
                "radius": float(errors.mean()),
            }
        )
    return clocks


def herald(rng, source, rails):
    _, _, mark, clear = source
    p_mark = abs(np.vdot(rails[1][0][:, 0], mark)) ** 2
    p_clear = abs(np.vdot(rails[0][0][:, 0], clear)) ** 2
    attempts = counts(
        rng, np.outer([1 - p_mark, p_mark], [1 - p_clear, p_clear]), SHOTS
    )
    assert attempts[1, 1] > 0
    return {
        "herald_order": [
            "mark_fail_clear_fail",
            "mark_fail_clear_pass",
            "mark_pass_clear_fail",
            "mark_pass_clear_pass",
        ],
        "hits": attempts.ravel().tolist(),
    }


def native_fringe(rng, rotation, slots, turns, swap, arm, spectator_marked=False):
    single = {
        "source_held": np.kron(rotation, IDENTITY),
        "return_held": np.kron(IDENTITY, rotation),
        "both_held": np.kron(rotation, rotation),
        "intermediate_address": np.kron(rotation, IDENTITY),
    }[arm]
    spectator = slots[:, 0 if spectator_marked else 1]
    spectator_after = np.kron(rotation, rotation) @ spectator
    spectator_phase = np.vdot(spectator, spectator_after)
    np.testing.assert_allclose(
        spectator_after, spectator_phase * spectator, atol=TOL, rtol=0
    )
    relative_phases = []
    sign_bookings = []
    for sign, turn in zip((1, -1), turns, strict=True):
        branch = np.kron(turn, turn) @ (np.eye(36) + sign * swap) @ slots[:, 0] / 2
        probability = np.vdot(branch, branch).real
        assert abs(probability - 0.5) <= TOL
        native = (
            spectator_phase * (slots.conj().T @ single @ branch) / np.sqrt(probability)
        )
        np.testing.assert_allclose(abs(native) ** 2, np.full(2, 0.5), atol=TOL, rtol=0)
        relative = sign * 2 * native[0].conjugate() * native[1]
        if arm == "intermediate_address":
            relative = 0j
        relative_phases.append(relative)
        sign_bookings.append(phase_records(rng, relative))
    np.testing.assert_allclose(relative_phases[0], relative_phases[1], atol=TOL, rtol=0)
    result = {
        "initial_sign_hits": counts(rng, [0.5, 0.5], SHOTS).tolist(),
        "held_phase_by_sign": sign_bookings,
    }
    if arm != "intermediate_address":
        result.update(
            {
                "signed_gap": float(
                    np.mean([item["signed_gap"] for item in sign_bookings])
                ),
                "gap_radius": float(
                    np.mean([item["gap_radius"] for item in sign_bookings])
                ),
            }
        )
    return result


def meter_drive(rng, value):
    hit = int(rng.binomial(SHOTS, np.round((1 + value / EXCHANGE) / 2, 13)))
    reading = EXCHANGE * (2 * hit / SHOTS - 1)
    error = 2 * EXCHANGE * radius(SHOTS)
    assert abs(reading - value) <= error
    return {"hits": hit, "reading": reading, "radius": error}


def work_meter(rng, source_detuning, gap_clear, gap_mark, clocks):
    # The matter+reservoir states have total charge one. The work pair has
    # another mark and a clear register in both settings.
    entries = {}
    for name, work_gap, lift in (
        ("matched", gap_clear - gap_mark, 1),
        ("upper_clear", 2 * gap_clear - gap_mark, 2),
    ):
        mismatch = work_gap - source_detuning
        h = np.array([[0, EXCHANGE], [EXCHANGE, mismatch]])
        forward = expm(-1j * PULSE * h)
        reverse = forward.conj().T
        np.testing.assert_allclose(reverse @ forward, np.eye(2), atol=TOL, rtol=0)
        values = {}
        work_read = lift * clocks[0]["estimate"] - clocks[1]["estimate"]
        work_radius = lift * clocks[0]["radius"] + clocks[1]["radius"]
        coupling = np.array([[0, EXCHANGE], [EXCHANGE, 0]])
        for leg, matrix, state in (
            ("charge_out_work_in", forward, 0),
            ("charge_in_work_out", reverse, 1),
        ):
            arrival = matrix[:, state]
            probabilities = abs(arrival) ** 2
            booking = counts(rng, probabilities, SHOTS)
            rate = float(booking[1 - state] / SHOTS)
            orientation = 1 - 2 * state
            drive = -float(np.vdot(arrival, coupling @ arrival).real)
            np.testing.assert_allclose(
                drive,
                orientation * mismatch * probabilities[1 - state],
                atol=TOL,
                rtol=0,
            )
            drive_read = meter_drive(rng, drive)
            values[leg] = {
                "joint_cold_slots_and_work_counts": booking.tolist(),
                "transfer": rate,
                "signed_work": orientation * rate * work_read,
                "work_radius": work_radius + radius(SHOTS) * abs(work_read),
                "switching_work": drive_read,
            }
        both = counts(rng, abs((reverse @ forward)[:, 0]) ** 2, SHOTS)
        if name == "matched":
            assert abs(mismatch) <= TOL
            assert values["charge_out_work_in"]["transfer"] == 1
            assert values["charge_in_work_out"]["transfer"] == 1
        else:
            assert values["charge_out_work_in"]["transfer"] < 0.9
        assert both[1] == 0
        entries[name] = {
            "work_gap": work_gap,
            "clear_rungs_at_work_exit": lift,
            "degree_of_detuning": mismatch,
            "legs": values,
            "reverse_complete_cycle": both.tolist(),
        }
    return entries


def station(rng, sources):
    rails, generator, rotation, slots, turns, swap = apparatus()
    gap_clear, gap_mark = [item[1] for item in rails]
    work_reference = clock_bank(rng, rails, generator)
    native_reference = [clock_bank(rng, rails, generator) for _ in sources]
    marks = [herald(rng, source, rails) for source in sources]
    comparisons = {}
    for k, source in enumerate(sources):
        observations = {
            "spectator_clear": native_fringe(
                rng, rotation, slots, turns, swap, "source_held"
            ),
            "spectator_marked": native_fringe(
                rng, rotation, slots, turns, swap, "source_held", spectator_marked=True
            ),
            "return_held": native_fringe(
                rng, rotation, slots, turns, swap, "return_held"
            ),
            "both_held": native_fringe(rng, rotation, slots, turns, swap, "both_held"),
            "intermediate_address": native_fringe(
                rng, rotation, slots, turns, swap, "intermediate_address"
            ),
        }
        # A uniform scalar weighted by total charge has the same phase on both
        # coherent placements. A local extra phase would be visible.
        for label, value in (
            ("spectator_clear", gap_clear - gap_mark),
            ("spectator_marked", gap_clear - gap_mark),
            ("return_held", gap_mark - gap_clear),
            ("both_held", 0),
        ):
            bank = observations[label]
            assert abs(bank["signed_gap"] - value) <= bank["gap_radius"]
        target = observations["spectator_clear"]
        other = observations["spectator_marked"]
        connected = target["signed_gap"] - other["signed_gap"]
        connected_error = target["gap_radius"] + other["gap_radius"]
        assert abs(connected) <= connected_error
        independent = native_reference[k]
        predicted = independent[0]["estimate"] - independent[1]["estimate"]
        prediction_radius = sum(row["radius"] for row in independent)
        assert (
            abs(target["signed_gap"] - predicted)
            <= target["gap_radius"] + prediction_radius
        )
        work_gap = work_reference[0]["estimate"] - work_reference[1]["estimate"]
        work_error = sum(row["radius"] for row in work_reference)
        assert abs(work_gap - target["signed_gap"]) <= work_error + target["gap_radius"]
        comparisons[source[0]] = {
            "clock_prediction": predicted,
            "clock_prediction_radius": prediction_radius,
            "native_placement": observations,
            "connected_detuning": connected,
            "connected_radius": connected_error,
            "work_meter": work_meter(
                rng, gap_clear - gap_mark, gap_clear, gap_mark, work_reference
            ),
        }
    # For native first-contact exchange alone the shelf is a spectator.
    # The all-compositions restriction is the simultaneous conservation of
    # both frame-resolved rung sums certified above.
    charged_only = np.zeros(2)
    for sign, turn in zip((1, -1), turns, strict=True):
        branch = np.kron(turn, turn) @ (np.eye(36) + sign * swap) @ slots[:, 0] / 2
        charged_only += np.abs(slots.conj().T @ branch) ** 2
    native_only = counts(rng, np.r_[charged_only, 0, 0], SHOTS)
    assert native_only[2:].sum() == 0
    native_shift = np.exp(-1j * 2.718 * np.array([1, 1]))
    np.testing.assert_allclose(
        native_shift[0].conjugate() * native_shift[1], 1, atol=TOL, rtol=0
    )
    return {
        "held_cold_heralds": marks,
        "native_only_charge_move_and_work_raise": native_only.tolist(),
        "work_reference_clocks": work_reference,
        "native_source_clocks": native_reference,
        "comparisons": comparisons,
    }


def acquire(archive):
    sources = enroll(archive)
    return {
        "design_sha256": digest(HERE / "DESIGN.md"),
        "native_cut_sha256": digest(cut.RECEIPT),
        "source_sha256": digest(removal.ARCHIVE),
        "sources": [row[0] for row in sources],
        "starts_per_counter": SHOTS,
        "dwell_exposure": DWELL,
        "pulse_exposure": PULSE,
        "stations": [station(np.random.default_rng(seed), sources) for seed in SEEDS],
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", type=Path)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    if args.write and not args.archive:
        parser.error("--write requires the archived sphere")
    result = acquire(args.archive)
    data = (json.dumps(result, separators=(",", ":"), allow_nan=False) + "\n").encode()
    if args.write:
        RECEIPT.write_bytes(gzip.compress(data, mtime=0))
    elif gzip.decompress(RECEIPT.read_bytes()) != data:
        raise SystemExit("Cold-sector replay differs from the receipt")
    for lab in result["stations"]:
        print("Cold heralds", [bank["hits"][-1] for bank in lab["held_cold_heralds"]])
        for source, sample in lab["comparisons"].items():
            print(
                source,
                [
                    (key, read.get("signed_gap"))
                    for key, read in sample["native_placement"].items()
                ],
                "Connected",
                sample["connected_detuning"],
                sample["connected_radius"],
                "Wrong-work transfer",
                sample["work_meter"]["upper_clear"]["legs"]["charge_out_work_in"][
                    "transfer"
                ],
            )


if __name__ == "__main__":
    main()
