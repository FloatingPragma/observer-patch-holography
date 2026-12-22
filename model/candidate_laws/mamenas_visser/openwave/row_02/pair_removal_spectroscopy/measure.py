"""Test a neutral-reference observer of the connected removal energy."""

import argparse
import gzip
import json
from math import asin, pi
from pathlib import Path

import numpy as np

from ...observer_atlas.smart_batch.records import counts, digest, radius
from ...row_11.large_slice.lepton_search import spectator_work_meter as lss
from ..local_rest_work import measure as separated
from ..released_energy_receiver import control_reset as clock

HERE = Path(__file__).resolve().parent
RECEIPT = HERE / "records.json.gz"
SEEDS = (294841, 294857)
STARTS = 2**27
TIMES = (0, 0.25, 0.5, 1)
ANGLE = 0.23
OSCILLATOR = pi / 11
REFERENCE_GAP = 2 * OSCILLATOR
MODES = {
    # W11-only energy, reference-shared phase, and material-only phase slopes.
    "separable": (0, 0, 0),
    "paired_energy": (ANGLE, 0, 0),
    "common_timing": (0, ANGLE, 0),
    "material_timing": (0, 0, ANGLE),
}


# Code order on each line: marked/dark and clear/bright.
RAILS = tuple((2 * (j + 3), 2 * j + 1) for j in range(3))


def conversion_pulse(area, axis=0.0):
    coupling = np.zeros((12, 12), complex)
    for material, neutral in RAILS:
        coupling[neutral, material] = np.exp(1j * axis)
        coupling[material, neutral] = np.exp(-1j * axis)
    supported = coupling @ coupling
    return np.eye(12) + (np.cos(area) - 1) * supported - 1j * np.sin(area) * coupling


PULSE = conversion_pulse(pi / 4)[np.ix_(RAILS[0], RAILS[0])]

check = separated.check


def native_controls(edge):
    """Audit ordinary/retained contacts on two material slots and a separate pointer."""
    law = separated.singleton.law
    swap = np.eye(36).reshape(6, 6, 36).swapaxes(0, 1).reshape(36, 36)
    local_number = (np.arange(6) >= 3).astype(int)
    number = (local_number[:, None] + local_number[None, :]).ravel()
    distinguish = number[:, None] != number
    bright = np.arange(2) == 1
    for setting in law.CONTRAST_RANGE:
        full = law.pair_kraus(law.seam_kraus(edge, setting))
        for operation in full:
            for selection in (
                np.eye(36),
                (np.eye(36) + swap) / 2,
                (np.eye(36) - swap) / 2,
            ):
                gate = operation @ selection
                check(gate[distinguish], 0)
                joint = np.kron(gate, np.eye(2)).reshape(36, 2, 36, 2)
                check(joint[:, bright, :, 0], 0)
    sharp = (np.eye(36) - swap) / 2
    for i in range(3):
        for j in range(3, 6):
            original, exchanged = 6 * j + i, 6 * i + j
            check(sharp[exchanged, original], -0.5)
    transfer = np.diag([1, 0])
    midpoint = PULSE @ PULSE
    assert np.max(abs(midpoint @ transfer - transfer @ midpoint)) > 0.9
    return {
        "joint_material_basis_inputs": 36,
        "bright_pointer_from_dark": 0,
        "changes_of_total_marked_occupation": 0,
        "selected_marked_to_reservoir_move_per_sign": 0.25,
    }


def pulse_law(marked, cleared, time, phase, *, echo=False):
    """Read the concrete two-pulse amplitudes and the neutral pointer labels."""
    rate = np.asarray([marked, cleared])
    half = np.exp(-1j * time * rate / 2)
    initial = PULSE[:, 0] * half
    # This supplied inversion must interchange both rays with a common phase.
    middle = PULSE @ PULSE @ initial if echo else initial
    delay = middle * half
    settings = (phase, phase - pi / 2)
    probabilities = []
    for angle in settings:
        after_delay = np.array([delay[0], delay[1] * np.exp(1j * angle)])
        terminal = PULSE.conj().T @ after_delay
        probabilities.append(abs(terminal) ** 2)
    output = np.array(probabilities)
    check(output.sum(axis=-1), 1)
    # Stored labels are marked/dark and clear/excited. The signed X and Y
    # means therefore reconstruct the phase on this same transition.
    expected = phase if echo else (marked - cleared) * time + phase
    expected_sign = -1 if echo else 1
    check(
        output[:, 0] - output[:, 1],
        expected_sign * np.array([np.cos(expected), np.sin(expected)]),
    )
    return output


def sample_counts(rng, law, populations):
    actual = [
        counts(rng, quadrature * populations[:, None], STARTS) for quadrature in law
    ]
    return np.array(actual).tolist()


def station_banks(rng, populations, gaps):
    modes = {}
    for name, (pair_work, common, private) in MODES.items():
        contexts = {}
        for held in (0, 1):
            observations = {}
            for time in TIMES:
                material = {
                    key: np.stack(
                        [
                            pulse_law(
                                j * gaps[1] + held * pair_work,
                                j * gaps[0] + OSCILLATOR,
                                time,
                                held * time * (common + private),
                                echo=use_echo,
                            )
                            for j in (-1, 0, 1)
                        ],
                        axis=1,
                    )
                    for key, use_echo in (("material", False), ("echo", True))
                }
                reference = pulse_law(
                    REFERENCE_GAP, OSCILLATOR, time, held * time * common
                )
                observations[str(time)] = {
                    **{
                        key: sample_counts(rng, dist, populations)
                        for key, dist in material.items()
                    },
                    "reference": [counts(rng, p, STARTS).tolist() for p in reference],
                }
            contexts[str(held)] = observations
        modes[name] = contexts
    return modes


def read_phase(quadratures):
    ratios = [(int(x) - int(y)) / (int(x) + int(y)) for x, y in quadratures]
    errors = [radius(int(x) + int(y), 2) for x, y in quadratures]
    signal = complex(*ratios)
    disk = float(np.linalg.norm(errors))
    assert abs(signal) > disk
    return signal / abs(signal), asin(disk / abs(signal))


def context_phase(meters, time, key, orbital=None):
    terms = []
    widths = []
    for context, wait in ((1, time), (0, time), (1, 0), (0, 0)):
        raw = np.array(meters[str(context)][str(wait)][key])
        assert (raw.sum(axis=tuple(range(1, raw.ndim))) == STARTS).all()
        quadratures = raw if orbital is None else raw[:, orbital, :]
        value, band = read_phase(quadratures)
        terms.append(value)
        widths.append(band)
    # Held minus blank at t, less the same difference at zero delay.
    phase = terms[0] * terms[1].conjugate() * terms[2].conjugate() * terms[3]
    return phase, sum(widths)


def reduce_banks(modes):
    summary = {}
    for label, instrument in modes.items():
        a, common, private = MODES[label]
        intervals = []
        for time in TIMES[1:]:
            ref, ref_error = context_phase(instrument, time, "reference")
            assert abs(np.angle(ref) / time - common) <= ref_error / time
            for orbital in range(3):
                raw, error = context_phase(instrument, time, "material", orbital)
                echo, echo_error = context_phase(instrument, time, "echo", orbital)
                assert (
                    abs(np.angle(echo) / time - common - private) <= echo_error / time
                )
                intervals_by_control = {}
                for key, cal, error_cal, expected in (
                    ("independent_reference", ref, ref_error, a + private),
                    ("same_source_echo", echo, echo_error, a),
                ):
                    value = float(np.angle(raw * cal.conjugate()) / time)
                    width = (error + error_cal) / time
                    assert abs(value - expected) <= width
                    if expected:
                        assert value - width > 0
                    intervals_by_control[key] = [value - width, value + width]
                intervals.append(
                    {"dwell": time, "orbital": orbital, **intervals_by_control}
                )
        summary[label] = intervals
    return summary


def calibrate_converter(rng, basis):
    """Test the full proposed material/neutral gate and both midpoint phases."""
    coordinate = np.kron(basis, np.eye(2))
    arms = {}
    for label, axis in (("matched_axis", 0.0), ("rotated_midpoint_axis", 0.17)):
        code = conversion_pulse(pi / 4, axis)
        gate = coordinate @ code @ coordinate.conj().T
        check(gate.conj().T @ gate, np.eye(12))
        code = coordinate.conj().T @ gate @ coordinate
        middle = code @ code
        check(middle, conversion_pulse(pi / 2, axis))
        reads = []
        for slots in RAILS:
            outside = sorted(set(range(12)) - set(slots))
            check(code[np.ix_(outside, slots)], 0)
            pulse = code[np.ix_(slots, slots)]
            midpoint = middle[np.ix_(slots, slots)]
            check(abs(pulse) ** 2, np.full((2, 2), 0.5))
            check(abs(midpoint) ** 2, np.array([[0, 1], [1, 0]]))
            # The launch and read keep the same declared neutral phase.
            # A relative midpoint rotation appears twice in the fringe.
            design = (
                PULSE.conj().T
                @ np.diag([1, np.exp(1j * theta)])
                @ midpoint
                @ PULSE[:, 0]
                for theta in (0, -pi / 2)
            )
            quads = [
                counts(rng, abs(terminal) ** 2, STARTS).tolist() for terminal in design
            ]
            phase, uncertainty = read_phase([pair[::-1] for pair in quads])
            observed = float(np.angle(phase))
            assert abs(observed - 2 * axis) <= uncertainty
            if axis:
                assert observed > uncertainty
            reads.append(
                {
                    "input_then_single_pulse_level": [
                        counts(rng, abs(v) ** 2, STARTS).tolist() for v in pulse.T
                    ],
                    "input_then_midpoint_level": [
                        counts(rng, abs(v) ** 2, STARTS).tolist() for v in midpoint.T
                    ],
                    "midpoint_phase_quadratures": quads,
                    "relative_phase_interval": [
                        observed - uncertainty,
                        observed + uncertainty,
                    ],
                }
            )
        arms[label] = reads
    return arms


def large_slice_candidate():
    """Qualify the supplied reader on the authenticated first 10M candidate stock."""
    _, words, stocks, capture_sha256 = lss.enrolled()
    assert int(words[0]) == 1 << 8
    edge = lss.lab.PORTS
    rotations = [lss.lab.sim.rotation(*edge, count) for count in range(9)]
    number = np.diag(np.repeat([0, 1], 3))
    total = np.kron(number, np.eye(6)) + np.kron(np.eye(6), number)
    swap = np.eye(36).reshape(6, 6, 36).swapaxes(0, 1).reshape(36, 36)
    for turn in rotations:
        check(turn[:3, 3:], 0)
        check(turn[3:, :3], 0)
        for sign in (1, -1):
            member = np.kron(turn, turn) @ (np.eye(36) + sign * swap) / 2
            check(member @ total, total @ member)
    basis = np.zeros((6, 6), complex)
    gaps = []
    for start in (0, 3):
        block = slice(start, start + 3)
        eigenvalues, vectors = np.linalg.eig(rotations[1][block, block])
        order = np.argsort(np.angle(eigenvalues))[::-1]
        phases = np.angle(eigenvalues[order])
        check(phases, [phases[0], 0, -phases[0]])
        basis[block, block] = vectors[:, order]
        gaps.append(float(phases[0]))
    levels = abs(basis[3:, 3:].conj().T @ stocks[0, 8]) ** 2
    check(levels.sum(), 1)
    rng = np.random.default_rng(294891)
    banks = station_banks(rng, levels, gaps)
    return {
        "site": [6396870, 8],
        "peer": [6396871, 10],
        "capture_sha256": capture_sha256,
        "native_settings_checked": len(rotations),
        "clear_and_marked_gap_per_one_negative_turn": gaps,
        "source_populations": levels.tolist(),
        "supplied_reader_counts": banks,
        "derived": reduce_banks(banks),
        "configuration_calibration": calibrate_converter(rng, basis),
    }


def run():
    singleton = separated.singleton
    archived = json.loads(gzip.decompress(singleton.ARCHIVE.read_bytes()))
    a, b = separated.pick_sources(archived)
    assert a[1] == b[1]
    basis, gaps, _, _ = separated.calibrated_seam(a[1])
    native = native_controls(a[1])
    stations = []
    for seed in SEEDS:
        rng = np.random.default_rng(seed)
        reference = {
            "neutral_pointer": clock.clock(rng, OSCILLATOR),
            "known_reference": clock.clock(rng, REFERENCE_GAP),
            "source_clear": clock.clock(rng, gaps[0]),
            "source_marked": clock.clock(rng, gaps[1]),
        }
        ports = {}
        for key, donor in zip(("A", "B"), (a, b), strict=True):
            levels = abs(basis[3:, 3:].conj().T @ donor[2]) ** 2
            check(levels.sum(), 1)
            assert min(levels) > 0.015
            banks = station_banks(rng, levels, gaps)
            ports[key] = {
                "source_populations": levels.tolist(),
                "counts": banks,
                "derived": reduce_banks(banks),
            }
        stations.append(
            {
                "independent_clocks": reference,
                "active_station": ports,
                "converter_calibration": calibrate_converter(rng, basis),
            }
        )
    paths = (
        HERE / "DESIGN.md",
        Path(__file__),
        singleton.ARCHIVE,
        separated.RECEIPT,
        Path(separated.__file__),
        Path(clock.__file__),
        Path(lss.__file__),
        lss.lab.RECEIPT,
    )
    return {
        "schema": "oph.mamenas-visser.ow02.pair-removal-spectroscopy.v1",
        "sha256": {p.relative_to(HERE.parents[5]).as_posix(): digest(p) for p in paths},
        "sources": [a[0], b[0]],
        "seam": a[1],
        "native_controls": native,
        "mode_parameters": MODES,
        "neutral_pointer_spacing": OSCILLATOR,
        "independent_reference_transition": REFERENCE_GAP,
        "outcomes": [[1, 0], [0, 1]],
        "coupled_basis_rails": RAILS,
        "seeds": SEEDS,
        "starts_per_basis": STARTS,
        "stations": stations,
        "level_202_candidate": large_slice_candidate(),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    result = run()
    payload = (
        json.dumps(result, separators=(",", ":"), allow_nan=False) + "\n"
    ).encode()
    if args.write:
        RECEIPT.write_bytes(gzip.compress(payload, mtime=0))
    elif payload != gzip.decompress(RECEIPT.read_bytes()):
        raise SystemExit("Pair-removal spectroscopy receipt differs")
    print("Matched removal contexts, native null, energy and timing controls verified.")


if __name__ == "__main__":
    main()
