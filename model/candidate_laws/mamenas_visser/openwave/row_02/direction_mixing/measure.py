"""Read direction, selector and clock records on the same aligned release."""

import argparse
import gzip
import json
from math import pi
from pathlib import Path

import numpy as np
from scipy.spatial.transform import Rotation

from ...observer_atlas.smart_batch.records import digest, radius
from ...row_22.archive_phase import measure as archived
from ..matched_native_flight import measure as matched
from . import native_word

HERE = Path(__file__).resolve().parent
RECEIPT = HERE / "records.json.gz"
SHOTS = 2**52
SEEDS = (241731, 241739)
WINDINGS = matched.WINDINGS
MODES = {
    "definite_forward": (1.0, 1, False),
    "definite_reverse": (0.0, 1, False),
    "balanced_coherent": (0.5, 1, False),
    "quarter_plus_coherent": (0.75, 1j, False),
    "quarter_minus_coherent": (0.75, -1j, False),
    "quarter_plus_edge_recorded": (0.75, 1j, True),
    "quarter_minus_edge_recorded": (0.75, -1j, True),
}
DIRECTIONS = (1, -1)
check = matched.check
native = matched.native
reset = matched.reset


def common_rail(loop, settings):
    """Use the same orbital and winding reference on both native schedules."""
    n = len(loop)
    programs = [matched.period(loop, settings, direction) for direction in DIRECTIONS]
    _, frames, line, standing, lap, _ = programs[0]
    schedule = []
    positions = np.arange(n)
    for direction, (unitary, _, _, _, _, bookings) in zip(
        DIRECTIONS, programs, strict=True
    ):
        inverse = (positions - direction) % n
        marked_turns = unitary.reshape(n, 3, n, 3)[positions, :, inverse, :]
        clockwise_destination = (inverse + 1) % n
        # Read the clockwise one-step rotation in the common orbital frame.
        forward = programs[0][0].reshape(n, 3, n, 3)[
            clockwise_destination, :, inverse, :
        ]
        target = frames @ frames[clockwise_destination].transpose(0, 2, 1) @ forward
        correction = target @ marked_turns.transpose(0, 2, 1)
        if direction == 1:
            check(correction, np.repeat(np.eye(3)[None], n, axis=0))
        sites = frames @ line
        for k in WINDINGS:
            p = 2 * pi * k / n
            wave = np.exp(1j * p * positions)[:, None] * sites / np.sqrt(n)
            moved = (unitary @ wave.ravel()).reshape(n, 3)
            final = np.einsum("xij,xj->xi", correction, moved)
            check(final, standing * np.exp(-1j * direction * p) * wave)
        schedule.append(
            {
                "direction": direction,
                "bookings": bookings,
                "correction_angle_by_port": Rotation.from_matrix(correction)
                .magnitude()
                .tolist(),
            }
        )
    assert schedule[0]["bookings"][0][0] != schedule[1]["bookings"][0][0]
    reverse = schedule[1]["bookings"]
    assert schedule[0]["bookings"] == reverse[::-1]
    lap_read = np.angle(np.vdot(line, lap @ line)).item()
    check(lap_read / n, np.angle(standing))
    return line, standing, lap_read, schedule


def detector_law(size, winding, periods, clock, mode):
    """Compile every first refusal, selector output and terminal clock branch."""
    weight, plate, recorded = MODES[mode]
    p = 2 * pi * winding / size
    t = np.exp(-1j * p * np.array(DIRECTIONS))
    z = np.stack((clock * t, np.ones(2)))
    phase = np.array([1, plate])
    bright = np.array([weight, 1 - weight]) * phase
    dark = np.sqrt(weight * (1 - weight)) * np.array([1, -plate])
    hazards = np.power(4.0, -np.arange(size - 1))
    success = 4.0 ** (1 - size)
    waves = {(): np.ones(2) / np.sqrt(2)}
    outcomes = []
    for period in range(periods):
        continued = {}
        previous = period * (size - 1)
        for history, ray in waves.items():
            mass = np.vdot(ray, ray).real
            stop_tags = (
                [
                    (history + (d,), q)
                    for d, q in zip(DIRECTIONS, (weight, 1 - weight), strict=True)
                ]
                if recorded
                else [(history, 1)]
            )
            for visit, rate in enumerate(hazards):
                for tag, chance in stop_tags:
                    outcomes.extend(
                        (
                            (
                                ["wrong_sign", period, visit, tag],
                                previous + visit,
                                mass * rate * chance / 2,
                            ),
                            (
                                ["stay", period, visit, tag],
                                previous + visit + 1,
                                mass * rate * chance / 4,
                            ),
                        )
                    )
            for label, scale in (("bright", bright), ("dark", dark)):
                branches = ray[:, None] * z * scale * np.sqrt(success)
                after = (
                    [
                        (history + (direction,), branches[:, i])
                        for i, direction in enumerate(DIRECTIONS)
                    ]
                    if recorded
                    else [(history, branches.sum(axis=1))]
                )
                for route, value in after:
                    if label == "bright":
                        continued[route] = value
                    else:
                        outcomes.append(
                            (
                                [label, period, route],
                                previous + size - 1,
                                np.vdot(value, value).real,
                            )
                        )
        waves = continued

    final = np.array(list(waves.values()))
    cross = final[:, 0] * final[:, 1].conj()
    accepted = (abs(final) ** 2).sum(axis=1)
    overlap = (2 * cross).sum() / accepted.sum()
    check(sum(entry[2] for entry in outcomes) + accepted.sum(), 1)
    assert np.all(2 * abs(cross) <= accepted + matched.TOL)
    if recorded:
        overlap_expected = (
            clock * np.dot(abs(bright) ** 2, t) / np.vdot(bright, bright)
        ) ** periods
    else:
        active, idle = (clock * (bright @ t)) ** periods, bright.sum() ** periods
        overlap_expected = (
            2 * active * idle.conjugate() / (abs(active) ** 2 + abs(idle) ** 2)
        )
    check(overlap, overlap_expected)
    return outcomes, list(waves), accepted, cross


def draw_bank(rng, launch, labels, histories, accepted, correlation, total_moves):
    source = rng.multinomial(SHOTS, launch.ravel()).reshape(launch.shape)
    stopped = [p for _, _, p in labels]
    response = np.column_stack((accepted + correlation, accepted - correlation)) / 2
    probs = np.r_[stopped, response.clip(0).ravel()]
    check(probs.sum(), 1)
    probs[np.argmax(probs)] += 1 - probs.sum()
    rows = np.array([rng.multinomial(int(n), probs) for n in source[..., 2].ravel()])
    totals = rows.sum(axis=0)
    clock = totals[len(stopped) :].reshape(len(histories), 2)
    rungs = np.r_[
        [rungs for _, rungs, _ in labels], [total_moves] * (2 * len(histories))
    ]
    return {
        "source_counts": source.tolist(),
        "continuation_counts": rows.tolist(),
        "clock_counts": clock.sum(axis=0).tolist(),
        "borrowed_and_recovered_rungs": int(totals @ rungs),
    }


def clock_reads(rng, length, winding, periods, clock, mode, launch):
    labels, histories, accepted, cross = detector_law(
        length, winding, periods, clock, mode
    )
    banks = [
        draw_bank(
            rng, launch, labels, histories, accepted, quadrature, periods * (length - 1)
        )
        for quadrature in (2 * cross.real, 2 * cross.imag)
    ]
    return {
        "clock_banks": banks,
        "stopped_columns": [[label, rungs] for label, rungs, _ in labels],
        "clock_column_route_tags": histories,
        "winding_bins_on_completion": [winding, -winding],
    }


def material_bright(rng, length, winding, mode, launch):
    """A separate bright/dark bank times only the active material after booking."""
    weight, plate, recorded = MODES[mode]
    p = 2 * pi * winding / length
    amplitudes = np.array(
        (weight * np.exp(-1j * p), (1 - weight) * plate * np.exp(1j * p))
    )
    expected = float(
        np.sum(abs(amplitudes) ** 2) if recorded else abs(amplitudes.sum()) ** 2
    )
    expected = np.clip(expected, 0, 1).item()
    opportunity = 4.0 ** (1 - length)
    source = rng.multinomial(SHOTS, launch.ravel()).reshape(launch.shape)
    tags = np.array(
        [
            rng.multinomial(
                int(n),
                [1 - opportunity, opportunity * (1 - expected), opportunity * expected],
            )
            for n in source[..., 2].ravel()
        ]
    )
    _, dark, bright = map(int, tags.sum(axis=0))
    n = bright + dark
    interval = [max(0, bright / n - radius(n)), min(1, bright / n + radius(n))]
    assert interval[0] <= expected <= interval[1]
    return {
        "source_counts": source.tolist(),
        "continuation_counts": tags.tolist(),
        "interval": interval,
    }


def expected_gap(mode, p):
    weight, plate, recorded = MODES[mode]
    if recorded or np.isreal(plate):
        return 0.0
    a, b = weight, (1 - weight) * plate
    result = (
        (a * np.exp(-1j * p) + b * np.exp(1j * p))
        * (a * np.exp(1j * p) + b * np.exp(-1j * p))
        / (a + b) ** 2
    )
    return -np.angle(result).item() / 2


def compare_modes(rng, size, clock, launch):
    reports = {}
    for mode in MODES:
        probability = {k: material_bright(rng, size, k, mode, launch) for k in WINDINGS}
        comparison = {}
        for periods in (1, 2):
            observed = {
                k: clock_reads(rng, size, k, periods, clock, mode, launch)
                for k in WINDINGS
            }
            estimates = {
                k: matched.phase(*obs["clock_banks"]) for k, obs in observed.items()
            }
            intervals = {}
            phase_zero, width_zero = estimates[0]
            for k in (1, 2):
                plus, e_plus = estimates[k]
                minus, e_minus = estimates[-k]
                residual = float(np.angle(np.exp(1j * (plus + minus - 2 * phase_zero))))
                half_width = (e_plus + e_minus + 2 * width_zero) / (2 * periods)
                value = -residual / (2 * periods)
                interval = [value - half_width, value + half_width]
                exact = expected_gap(mode, 2 * pi * k / size)
                assert interval[0] <= exact <= interval[1], (
                    mode,
                    size,
                    k,
                    periods,
                    interval,
                    exact,
                )
                if exact != 0:
                    assert interval[0] * interval[1] > 0
                intervals[k] = interval
            comparison[periods] = {"clock_reads": observed, "even_gap": intervals}
        reports[mode] = {
            "material_bright_reads": probability,
            "clock_comparisons": comparison,
        }
    return reports


def clock_calibrations(rng, size, lap):
    ready = reset.READY
    borrowed = reset.shuttle(ready, 0)
    assert borrowed[2] == 1 and reset.shuttle(borrowed, 0) == ready
    return {
        "standing_lap": reset.clock(rng, lap),
        "spatial_phase": {k: reset.clock(rng, 2 * pi * k / size) for k in WINDINGS},
        "selector_quarter_turn": {
            sign: reset.clock(rng, sign * pi / 2) for sign in (-1, 1)
        },
        "switch": {
            "rung_clock": reset.clock(rng, reset.GAP),
            "ready": ready,
            "on_minus": borrowed,
            "after_recovery": ready,
        },
    }


def run():
    archive_receipt = json.loads(gzip.decompress(archived.RECEIPT.read_bytes()))
    excerpt = archive_receipt["center_excerpt"]
    _, held = native.replay_center(excerpt)
    old = json.loads(gzip.decompress(matched.RECEIPT.read_bytes()))
    original = json.loads(native.RECEIPT.read_text())
    assert old["sha256"]["center.records.json"] == excerpt["archive_file_sha256"]
    assert original["center_records_sha256"] == excerpt["archive_file_sha256"]
    assert original["topology_sha256"] == excerpt["topology_source_digest"]
    masks = np.frombuffer(bytes.fromhex(excerpt["banks_hex"]), dtype="u1").reshape(
        1000, 33
    )
    routes = []
    for route, saved in zip(original["selected"], old["routes"], strict=True):
        ports = route["ports"]
        assert saved["launch"] == ports
        controls = tuple(
            native.formation.rotation(*edge, native.SATURATED)
            for edge in route["edges"]
        )
        source_frames = matched.store.spectral_frames(controls)
        amplitude = reset.release(controls, source_frames)
        first = source_frames[0][3:, 3:]
        circuits = []
        for loop in saved["circuits"]:
            size = len(loop["loop"])
            panels = {}
            fixed_program = native_word.shared_word(loop["loop"])
            for stop in native.STOPS:
                settings = {
                    edge: int(mask).bit_count()
                    for edge, mask in zip(
                        native.law.LABELLING, masks[stop - 1, :30], strict=True
                    )
                }
                line, clock, lap, schedule = common_rail(loop["loop"], settings)
                population = (
                    (first.conj().T @ held[stop][ports[0]] @ first).diagonal().real
                )
                launch = (
                    matched.source_admission(amplitude, line)
                    * population[None, :, None]
                )
                check(launch.sum(), 1)
                stations = []
                for seed, old_station in zip(SEEDS, loop["stations"], strict=True):
                    for entry in schedule:
                        d = str(entry["direction"])
                        assert [
                            [list(edge), count] for edge, count in entry["bookings"]
                        ] == old_station["stops"][str(stop)][d]["bookings"]
                    assert (
                        old_station["range"]["circumference_half_return_ticks"] == size
                    )
                    rng = np.random.default_rng([seed, stop, *loop["loop"]])
                    stations.append(
                        {
                            "calibrations": clock_calibrations(rng, size, lap),
                            "modes": compare_modes(rng, size, clock, launch),
                            "single_native_word": native_word.compare(
                                rng, loop["loop"], clock, fixed_program
                            ),
                        }
                    )
                panels[stop] = {"native_schedules": schedule, "stations": stations}
            circuits.append(
                {"loop": loop["loop"], "range_half_return_ticks": size, "stops": panels}
            )
        routes.append({"source_ports": ports, "circuits": circuits})
    files = (
        HERE / "DESIGN.md",
        Path(__file__),
        matched.RECEIPT,
        Path(matched.__file__),
        Path(native_word.__file__),
        archived.RECEIPT,
        native.RECEIPT,
        reset.RECEIPT,
    )
    return {
        "schema": "oph.mamenas-visser.ow02.direction-mixing.v1",
        "sha256": {str(p.relative_to(HERE.parents[5])): digest(p) for p in files},
        "center_owner": excerpt["owner"],
        "starts_per_bank": SHOTS,
        "seeds": SEEDS,
        "source_axes": [
            "original_release_sign_word",
            "source_line",
            "aperture_refusal_line_refusal_admit",
        ],
        "material_only_count_order": ["failed_booking", "dark", "bright"],
        "single_native_word_starts": native_word.SHOTS,
        "modes": {
            label: [weight, float(np.angle(plate)), copied]
            for label, (weight, plate, copied) in MODES.items()
        },
        "routes": routes,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    body = (json.dumps(run(), separators=(",", ":"), allow_nan=False) + "\n").encode()
    if args.write:
        RECEIPT.write_bytes(gzip.compress(body, mtime=0))
    elif body != gzip.decompress(RECEIPT.read_bytes()):
        raise SystemExit("Direction-mixing record differs")
    print(
        "Direction mixing: two aligned releases, two ranges, three stops and seven controls"
    )


if __name__ == "__main__":
    main()
