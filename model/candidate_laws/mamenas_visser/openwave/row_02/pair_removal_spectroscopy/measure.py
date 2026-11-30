"""Test a neutral-reference observer of the connected removal energy."""

import argparse
import gzip
from itertools import product
import json
from math import asin, pi
from pathlib import Path

import numpy as np

from ...observer_atlas.smart_batch.records import counts, digest, radius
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
BALANCED = np.array([[1, 1], [1, -1]]) / np.sqrt(2)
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
    return {
        "joint_material_basis_inputs": 36,
        "bright_pointer_from_dark": 0,
        "changes_of_total_marked_occupation": 0,
    }


def pulse_law(marked, cleared, time, phase):
    """Read the concrete two-pulse amplitudes and the neutral pointer labels."""
    rate = np.asarray([marked, cleared])
    delay = np.exp(-1j * time * rate)
    settings = (phase, phase - pi / 2)
    probabilities = []
    for angle in settings:
        after_delay = np.array([delay[0], delay[1] * np.exp(1j * angle)]) / np.sqrt(2)
        terminal = BALANCED @ after_delay
        probabilities.append(abs(terminal) ** 2)
    output = np.array(probabilities)
    check(output.sum(axis=-1), 1)
    # Stored labels are marked/dark and clear/excited. The signed X and Y
    # means therefore reconstruct the phase on this same transition.
    expected = (marked - cleared) * time + phase
    check(output[:, 0] - output[:, 1], [np.cos(expected), np.sin(expected)])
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
                material = np.stack(
                    [
                        pulse_law(
                            j * gaps[1] + held * pair_work,
                            j * gaps[0] + OSCILLATOR,
                            time,
                            held * time * (common + private),
                        )
                        for j in (-1, 0, 1)
                    ],
                    axis=1,
                )
                reference = pulse_law(
                    REFERENCE_GAP, OSCILLATOR, time, held * time * common
                )
                observations[str(time)] = {
                    "material": sample_counts(rng, material, populations),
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
                result = float(np.angle(raw * ref.conjugate()) / time)
                width = (error + ref_error) / time
                assert abs(result - a - private) <= width
                if a + private:
                    assert result - width > 0
                intervals.append(
                    {
                        "dwell": time,
                        "orbital": orbital,
                        "corrected_interval": [result - width, result + width],
                    }
                )
        summary[label] = intervals
    return summary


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
        stations.append({"independent_clocks": reference, "active_station": ports})
    paths = (
        HERE / "DESIGN.md",
        Path(__file__),
        singleton.ARCHIVE,
        separated.RECEIPT,
        Path(separated.__file__),
        Path(clock.__file__),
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
        "seeds": SEEDS,
        "starts_per_basis": STARTS,
        "stations": stations,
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
