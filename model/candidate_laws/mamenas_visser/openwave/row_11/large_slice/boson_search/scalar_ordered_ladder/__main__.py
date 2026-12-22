"""Compare two scalar/charge orders with a preannounced directional herald."""

import argparse
import json
from math import log, pi, sqrt
from pathlib import Path

import numpy as np

from ..charged_address_doublet.__main__ import RIGHT_LOAD, clean, close, prepare
from ..collective_scalar_clock.__main__ import ensemble
from ..posted_charge_memory.__main__ import LOAD_LEFT, PORTS, booked_words, local_factors
from ..scalar_neutral_echo.__main__ import port_law, post, sharp_starts
from ..scalar_retained_current.__main__ import flip, power
from ..vertex_or_transient.__main__ import verify
from ..weak_scalar_record.__main__ import X, Y, chart_read, probe_frame, read_scalar, transport
from ...lepton_search.direct_x_arrival import booking
from ...lepton_search.electron_spin_charge import charge_readout
from ...lepton_search.shared_gauge_link.__main__ import dressed_exchange, tag


HERE = Path(__file__).resolve().parent
RECEIPT = HERE / "receipt.json"
SHOTS = 2**20
SEEDS = (591413, 591421)
PHASE = pi / 3
SIGNED_ADDRESS = RIGHT_LOAD - LOAD_LEFT
MARK = RIGHT_LOAD + LOAD_LEFT
CONTROLS = ("none", "common", "address_odd")
RADIUS = sqrt(log(2 * len(SEEDS) * 3 * 3 * len(CONTROLS) * (2 * 5 + 2) / .01) / (2 * SHOTS))


def scalar(wave, code, axes, scalar_phase):
    return read_scalar(wave, code, axes) * np.exp(1j * scalar_phase * RIGHT_LOAD[:, None, None])


def reference(starts, code, axes, scalar_phase):
    complete = [chart_read(scalar(start, code, axes, scalar_phase), code)[i]
                for i, start in enumerate(starts)]
    close([power(wave[..., 1]) for wave in complete], 1/6)
    return np.vdot(*complete)


def compare(start, code, axes, scalar_phase, alpha, beta, rest, address, *, use_exchange=True):
    prepared = scalar(start, code, axes, scalar_phase)
    if use_exchange:
        first_order = flip(prepared, code)
        second_order = scalar(flip(start, code), code, axes, scalar_phase)
    else:
        first_order = second_order = prepared
    weight = SIGNED_ADDRESS * np.exp(1j * (alpha * MARK - beta * SIGNED_ADDRESS))
    second_order = second_order * weight[:, None, None]
    terminal = transport(code, rest)
    return np.array([port_law(post((first_order + s * second_order) / 2, rest), terminal, address)
                     for s in (1, -1)])


def calibrated(rng, gamma):
    probabilities = (1 + np.array([gamma.real, gamma.imag])) / 2
    counts = rng.binomial(SHOTS, np.clip(probabilities, 0, 1))
    assert np.max(abs(counts/SHOTS-probabilities)) < RADIUS
    measured = 2*counts/SHOTS-1
    return counts, measured[0] + 1j * measured[1]


def wrong_input(laws, address):
    # The positive port announces raise. On a right input that is the wrong command.
    # The negative port announces lower. On a left input that is the wrong command.
    return laws[1-address, 1]


def bank(rng, starts, code, axes, scalar_phase, gamma, rest):
    sharp_counts, estimated_overlap = calibrated(rng, gamma)
    estimate = float(np.angle(estimated_overlap))
    settings = {"none": (0, 0), "common": (-estimate, 0), "address_odd": (0, estimate)}
    outcomes = []
    for mode, (alpha, beta) in settings.items():
        for address, start in enumerate(starts):
            law = compare(start, code, axes, scalar_phase, alpha, beta, rest, address)
            close(law.sum(), 1)
            close(law[:, 0], 0)
            exact = wrong_input(law, address)
            signed_phase = alpha - (1-2*address)*beta
            sharp_gamma = gamma if address == 0 else gamma.conjugate()
            wrong_forecast = (1 - (np.exp(1j*signed_phase)*sharp_gamma).real) / 2
            close(exact.sum(), wrong_forecast)
            calibrated_gamma = estimated_overlap if address == 0 else estimated_overlap.conjugate()
            forecast = (1 - (np.exp(1j*signed_phase)*calibrated_gamma).real) / 2
            forecast_radius = sqrt(2)*RADIUS
            interval = [max(0, forecast-forecast_radius), min(1, forecast+forecast_radius)]
            flat = np.clip(law.ravel(), 0, 1)
            counts = rng.multinomial(SHOTS, flat/flat.sum()).reshape(law.shape)
            measured = wrong_input(counts, address)/SHOTS
            assert abs(measured.sum()-wrong_forecast) < RADIUS
            assert interval[0]-RADIUS <= measured.sum() <= interval[1]+RADIUS
            assert abs(measured[1, 0]-exact[1, 0]) < RADIUS
            if abs(gamma) < .9:
                assert measured.sum() >= (1-abs(gamma))/2 - RADIUS
            if mode == "address_odd" and abs(gamma) > .99:
                assert wrong_forecast <= 12 * RADIUS**2
            outcomes.append({"setting": mode, "right_launch": address,
                             "frozen_common_and_odd_phase": [alpha, beta],
                             "wrong_command_probability": wrong_forecast,
                             "wrong_command_forecast_from_sharp_counts": interval,
                             "joint_probability_by_command_herald_address_flag_tag": law,
                             "counts_by_command_herald_address_flag_tag": counts.tolist()})
    return {"sharp_real_and_quadrature_bright_counts": sharp_counts.tolist(),
            "estimated_scalar_overlap_phase": estimate, "outcomes": outcomes}


def panel(word, frames, trace, shifted, spectator, rngs):
    idx, = [i for i, (ports, _) in enumerate(word) if ports == PORTS]
    code = transport(frames, local_factors(word[:idx]))
    rest = local_factors(word[idx:])
    starts = sharp_starts(code, spectator)
    native_control = []
    for address, start in enumerate(starts):
        result = compare(start, code, np.stack((trace, trace)), 0, 0, 0,
                         rest, address, use_exchange=False)
        close(result[:, 1], 0)
        close(result.sum(), 1)
        native_control.append(result)

    preparations = []
    for label, projector, scalar_phase, nominal in (
        ("matched", trace, 0, 1),
        ("same_count_rotated", shifted, 0, 7/9),
        ("phase_only", trace, PHASE, np.exp(1j*PHASE)),
    ):
        axes = np.stack((trace, projector))
        gamma = reference(starts, code, axes, scalar_phase)
        close(gamma, nominal)
        for address, start in enumerate(starts):
            raw = compare(start, code, axes, scalar_phase, 0, 0, rest, address)
            if label == "same_count_rotated":
                close(wrong_input(raw, address)[1, 0], 1/72)
            if label == "matched":
                close(wrong_input(raw, address), 0)
                close(raw[address, 1].sum(), 1)
        preparations.append({"preparation": label, "exact_sharp_overlap": [gamma.real, gamma.imag],
                             "simulated_banks": [bank(rng, starts, code, axes, scalar_phase, gamma, rest)
                                                 for rng in rngs]})
    return {"seam": f"{word[idx][1]:02x}", "ordinary_posted_control": native_control,
            "preparations": preparations}


def run():
    words, archive = booked_words()
    frame, host, _, record = booking()
    assert (record["source"], record["clear_receiver"]) == PORTS
    charge = charge_readout(frame[:, 0])
    assert charge["source_minus_clear_reference_coulomb_units"] == 1
    permutation = dressed_exchange()
    code = np.stack([prepare(tag(axis, True), tag(host, False), permutation)
                     for axis in frame.T]).transpose(2, 1, 0)
    design = json.loads((HERE.parent / "collective_scalar_clock" / "design.json").read_bytes())
    trace, _, _, _, _, mismatch = ensemble(design)
    spectator = (X + Y) / sqrt(2)
    moved = np.kron(np.eye(3), probe_frame(spectator))
    rngs = [np.random.default_rng(seed) for seed in SEEDS]
    panels = [{"sweep": date, **panel(word, code, trace, moved @ trace @ moved.T, spectator, rngs)}
              for date, word in words]
    return clean({"archive": archive, "booking": record, "charge_reference": charge,
                  "trace_calibration_residual": mismatch, "injected_scalar_phase": PHASE,
                  "shots_per_setting": SHOTS, "bank_seeds": SEEDS,
                  "simultaneous_99_probability_radius": RADIUS, "panels": panels})


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    result = run()
    if args.write:
        RECEIPT.write_text(json.dumps(result, separators=(",", ":"), allow_nan=False) + "\n")
    else:
        verify(json.loads(RECEIPT.read_bytes()), result)
    print("Verified fixed-command scalar orders and their compensated charge records.")
