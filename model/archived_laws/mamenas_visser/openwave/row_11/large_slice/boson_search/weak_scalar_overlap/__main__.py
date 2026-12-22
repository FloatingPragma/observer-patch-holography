"""Forecast the signed scalar echo from a separately compared phase reference."""

import argparse
import json
from math import log, pi, sqrt
from pathlib import Path

import numpy as np

from ..charged_address_doublet.__main__ import RIGHT_LOAD, clean, close, prepare
from ..collective_scalar_clock.__main__ import ensemble
from ..posted_charge_memory.__main__ import PORTS, apply, booked_words, local_factors
from ..vertex_or_transient.__main__ import verify
from ..weak_scalar_record.__main__ import (
    X, Y, charge_pulse, chart_write, probe_frame, read_scalar, receive, transport,
)
from ...lepton_search.direct_x_arrival import booking
from ...lepton_search.shared_gauge_link.__main__ import dressed_exchange, tag


HERE = Path(__file__).resolve().parent
RECEIPT = HERE / "receipt.json"
SEEDS = (401521, 401527)
SHOTS = 2**20
MODES = ("matched", "rotated", "phase_positive", "phase_negative")
ANALYZERS = (1, -1j)
RADIUS = sqrt(log(2 * 3 * len(MODES) * 2 * len(SEEDS) * (4 + 2 * 8) / .01) / (2 * SHOTS))


def record_vector(trace, source):
    flag_yes = trace @ source
    return np.r_[source - flag_yes, flag_yes]


def reference_read(trace, other, phase, source):
    """Use a separate common-chart scalar comparison with no charge pulse."""
    left = record_vector(trace, source)
    right = phase * record_vector(other, source)
    gamma = np.vdot(left, right)
    close([np.linalg.norm(left), np.linalg.norm(right)], [1, 1])
    two_specimens = np.outer(left, right)
    minus = np.linalg.norm((two_specimens - two_specimens.T) / 2) ** 2
    real, imaginary = [np.linalg.norm((left + factor * right) / 2) ** 2 for factor in ANALYZERS]
    close([minus, real, imaginary], [(1 - abs(gamma)**2) / 2, (1 + gamma.real) / 2, (1 + gamma.imag) / 2])
    if other is trace:
        close(np.outer(left, left.conj()), np.outer(right, right.conj()))
    return gamma, [real, imaginary, minus]


def plate(wave, phase):
    """Use the independently labelled compensated link to set the echo phase."""
    return wave * np.where(RIGHT_LOAD == 1, phase, 1)[:, None, None]


def prediction_interval(split, ramsey):
    below, above = max(0, split - RADIUS), min(1, split + RADIUS)
    extremes = [below * (1 - below), above * (1 - above)]
    if below <= .5 <= above:
        extremes.append(.25)
    return [4 * min(extremes) * max(0, 1 - ramsey - RADIUS),
            4 * max(extremes) * min(1, 1 - ramsey + RADIUS)]


def compare(archive_word, trace, pairs, code, permutation, vector, rngs):
    index, = [i for i, (edge, _) in enumerate(archive_word) if edge == PORTS]
    byte = archive_word[index][1]
    angle = pi * (1 + byte.bit_count()) / 16
    prefix, suffix = local_factors(archive_word[:index]), local_factors(archive_word[index:])
    calibrated = transport(code, prefix)
    terminal = transport(calibrated, suffix)
    stock = np.outer(X, vector)
    tag_rate = np.linalg.norm(record_vector(trace, stock.ravel()).reshape(2, 3, 3)[:, 0])**2
    close(tag_rate, 7 / 9)
    records = {}
    for name, (other, phase) in pairs.items():
        gamma, phase_laws = reference_read(trace, other, phase, stock.ravel())
        outcomes = []
        for address in (0, 1):
            launched = np.zeros((2, 3, 3, 2), dtype=complex)
            launched[address, :, :, 0] = stock
            start = chart_write(launched, calibrated)
            forward = charge_pulse(start, prefix, permutation, angle)
            q = float(receive(forward, calibrated, address)[1].sum())
            close(q, np.sin(angle)**2)
            projectors = np.stack((trace, other))
            middle = plate(read_scalar(forward, calibrated, projectors), phase)
            ordinary = plate(read_scalar(start, calibrated, projectors), phase)
            ordinary = apply(ordinary.reshape(len(ordinary), -1), suffix).reshape(ordinary.shape)
            close(receive(ordinary, terminal, address)[1], 0)
            laws = []
            for offset in ANALYZERS:
                undone = charge_pulse(plate(middle, offset), prefix, permutation, -angle)
                output = apply(undone.reshape(len(undone), -1), suffix).reshape(undone.shape)
                law = receive(output, terminal, address)
                close(law[1].sum(), 2 * q * (1 - q) * (1 - (offset * gamma).real))
                laws.append(law)
            if name == "matched":
                close(laws[0][1], 0)
            if name.startswith("phase_"):
                # This arm changes only the phase between addresses. The
                # material and scalar flag records on either address are fixed.
                close([law[:, :, 0].sum() for law in laws], [tag_rate, tag_rate])
            banks = []
            for rng in rngs:
                calibrations = rng.binomial(SHOTS, np.clip([q, *phase_laws], 0, 1))
                rates = calibrations / SHOTS
                close_expected = np.array([q, *phase_laws])
                assert np.max(abs(rates - close_expected)) < RADIUS
                reads = []
                for axis, law in enumerate(laws):
                    full = np.clip(law.ravel(), 0, 1)
                    bins = rng.multinomial(SHOTS, full / full.sum())
                    observed = bins[4:].sum() / SHOTS
                    lower, upper = prediction_interval(rates[0], rates[axis + 1])
                    assert abs(observed - law[1].sum()) < RADIUS
                    assert lower - RADIUS <= observed <= upper + RADIUS
                    reads.append({"joint_address_flag_and_X_counts": bins.tolist(),
                                  "observed_opposite_address_rate": observed,
                                  "forecast_from_independent_references": [lower, upper]})
                banks.append({"split_real_imaginary_swap_counts": calibrations.tolist(), "echoes": reads})
            outcomes.append({"start_loaded_on_right": address, "exact_joint_laws": laws, "observer_banks": banks})
        records[name] = {"independent_complex_overlap": [gamma.real, gamma.imag],
                         "phase_reference_laws": phase_laws, "by_start": outcomes}
    for address in (0, 1):
        negative = records["phase_negative"]["by_start"][address]["exact_joint_laws"]
        positive = records["phase_positive"]["by_start"][address]["exact_joint_laws"]
        close(negative[0], positive[0])
        assert negative[1][1].sum() - positive[1][1].sum() > .4
    return {"byte": f"{byte:02x}", "split_angle_rad": angle, "instruments": records}


def run():
    words, provenance = booked_words()
    frame, host, _, metadata = booking()
    assert (metadata["source"], metadata["clear_receiver"]) == PORTS
    permutation = dressed_exchange()
    code = np.stack([prepare(tag(axis, True), tag(host, False), permutation)
                     for axis in frame.T]).transpose(2, 1, 0)
    design = json.loads((HERE.parent / "collective_scalar_clock" / "design.json").read_bytes())
    trace, _, _, _, _, calibration_error = ensemble(design)
    vector = (X + Y) / sqrt(2)
    rotation = np.kron(np.eye(3), probe_frame(vector))
    rotated = rotation @ trace @ rotation.T
    pairs = dict(zip(MODES, ((trace, 1), (rotated, 1), (trace, np.exp(1j*pi/3)),
                            (trace, np.exp(-1j*pi/3))), strict=True))
    rngs = [np.random.default_rng(seed) for seed in SEEDS]
    return clean({"archive": provenance, "booking": metadata,
                  "trace_calibration_residual": calibration_error,
                  "bank_seeds": SEEDS, "shots_per_comparison": SHOTS,
                  "simultaneous_99_percent_count_margin": RADIUS,
                  "panels": [{"sweep": sweep, **compare(word, trace, pairs, code, permutation, vector, rngs)}
                             for sweep, word in words]})


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    result = run()
    if args.write:
        RECEIPT.write_text(json.dumps(result, separators=(",", ":"), allow_nan=False) + "\n")
    else:
        verify(json.loads(RECEIPT.read_bytes()), result)
    print("Verified independent scalar overlap forecasts and same-event signed charge echoes.")
