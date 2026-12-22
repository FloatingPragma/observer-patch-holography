"""Read a scalar flag, signed weak arrival, and compensated link together."""

import argparse
import json
from math import log, pi, sqrt
from pathlib import Path

import numpy as np

from ..charged_address_doublet.__main__ import LINK, RIGHT_LOAD, clean, close, fractional, prepare
from ..collective_scalar_clock.__main__ import ensemble
from ..posted_charge_memory.__main__ import GAUSS_MISMATCH, PORTS, apply, booked_words, local_factors
from ..vertex_or_transient.__main__ import verify
from ...lepton_search.direct_x_arrival import booking
from ...lepton_search.electron_spin_charge import charge_readout
from ...lepton_search.shared_gauge_link.__main__ import dressed_exchange, tag


HERE = Path(__file__).resolve().parent
SHOTS = 2**20
SEEDS = (807109, 807113)
X, Y = np.eye(3)[:2]


def transport(code, turns):
    return np.stack([apply(address, turns) for address in code])


def chart_read(wave, code):
    return np.einsum("ami,mjf->aijf", code.conj(), wave)


def chart_write(wave, code):
    return np.einsum("ami,aijf->mjf", code, wave)


def charge_pulse(wave, prefix, permutation, angle):
    """Apply the dressed exchange in the material frames at the booked visit."""
    inverse = [turn.conj().T for turn in prefix]
    launched = apply(wave.reshape(len(wave), -1), inverse)
    moved = fractional(launched, permutation, angle)
    return apply(moved, prefix).reshape(wave.shape)


def read_scalar(wave, code, trace):
    """An independent path flag compares the identity with a trace reflection."""
    stock = chart_read(wave, code)
    close(chart_write(stock, code), wave)
    changed = stock[..., ::-1] - stock
    marked_trace = np.einsum("aij,ajf->aif", trace, changed.reshape(2, 9, 2))
    return wave + chart_write(marked_trace.reshape(stock.shape), code)


def receive(wave, terminal, address):
    close(np.sum(abs(wave) ** 2), 1)
    close(wave[GAUSS_MISMATCH], 0)
    output = chart_read(wave, terminal)
    close(chart_write(output, terminal), wave)
    for final_address in (0, 1):
        joint_charge = (RIGHT_LOAD == final_address) & (LINK == final_address)
        close(np.sum(abs(wave[joint_charge]) ** 2), np.sum(abs(output[final_address]) ** 2))
    tagged = abs(output[:, 0, :, :]) ** 2
    other = abs(output[:, 1:, :, :]) ** 2
    # Keep both scalar outcomes on both signed positions and both tag outcomes.
    return np.stack((tagged.sum(axis=1), other.sum(axis=(1, 2))), axis=2)[[address, 1-address]]


def probe_frame(vector):
    """Quarter-turn about the independently delivered spectator's own axis."""
    quarter = np.outer(vector, vector) + np.cross(vector, np.eye(3)).T
    close(quarter.T @ quarter, np.eye(3))
    close(np.linalg.det(quarter), 1)
    close(quarter @ vector, vector)
    return quarter


def compare(trace, shifted, vector, source, code, prefix, suffix, permutation):
    projector_pairs = {
        "matched": np.stack((trace, trace)),
        "count_matched_rotated": np.stack((trace, shifted)),
        "coherent_undo": np.stack((trace, shifted)),
        "posted_only": np.stack((trace, shifted)),
    }
    terminal = transport(code, suffix)
    results = []
    for address in (0, 1):
        launch = np.zeros((2, 3, 3, 2), dtype=complex)
        launch[address, :, :, 0] = np.outer(source, vector)
        start = chart_write(launch, code)
        split = charge_pulse(start, prefix, permutation, pi/4)
        direct = charge_pulse(start, prefix, permutation, pi/2)
        direct = apply(direct.reshape(len(direct), -1), suffix).reshape(direct.shape)
        directions = receive(direct, terminal, address)
        close(directions[1].sum(), 1)
        close(directions[1, 0, 0], float(np.array_equal(source, X)))
        scalar_counts = {}
        echoes = {}
        for arm, axes in projector_pairs.items():
            trial = read_scalar(start, code, axes)
            scalar_counts[arm] = np.sum(abs(trial) ** 2, axis=(0, 1))
            if arm != "posted_only":
                trial = read_scalar(split, code, axes)
                if arm == "coherent_undo":
                    trial = read_scalar(trial, code, axes)
                trial = charge_pulse(trial, prefix, permutation, -pi/4)
            output = apply(trial.reshape(len(trial), -1), suffix).reshape(trial.shape)
            echoes[arm] = receive(output, terminal, address)
        close(list(scalar_counts.values()), np.broadcast_to(
            [1 - np.dot(source, vector) ** 2 / 3, np.dot(source, vector) ** 2 / 3],
            (len(scalar_counts), 2),
        ))
        close([echoes[arm][1] for arm in ("matched", "coherent_undo", "posted_only")], 0)
        close(echoes["coherent_undo"][0, 0, 0], float(np.array_equal(source, X)))
        results.append({
            "initial_right_address_load": address,
            "signed_half_turn_right_load_change": 1 - 2 * address,
            "single_address_flag_laws": scalar_counts,
            "same_arrival_joint_laws": echoes,
        })
    return results


def observed_counts(rows):
    # Draw joint address, scalar and transported-tag bins from each offered panel.
    labels, probabilities, calibration = [], [], []
    for row in rows:
        for name, panel in row["prepared_scalar_stocks"].items():
            for address in panel:
                for arm, law in address["same_arrival_joint_laws"].items():
                    labels.append((row["sweep"], name, address["initial_right_address_load"], arm))
                    probabilities.append(law.ravel())
                    calibration.append(address["single_address_flag_laws"][arm][1])
    probabilities = np.asarray(probabilities).clip(0, 1).round(12)
    probabilities /= probabilities.sum(axis=1, keepdims=True)
    banks = np.stack([
        [np.random.default_rng([seed, index]).multinomial(SHOTS, rates)
         for index, rates in enumerate(probabilities)]
        for seed in SEEDS
    ])
    calibration = np.asarray(calibration).clip(0, 1).round(12)
    reference_banks = np.stack([
        np.random.default_rng([seed, len(labels)]).binomial(SHOTS, calibration)
        for seed in SEEDS
    ])
    radius = sqrt(log(2 * (banks.size + reference_banks.size) / .01) / (2 * SHOTS))
    assert np.max(abs(banks / SHOTS - probabilities)) < radius
    assert np.max(abs(reference_banks / SHOTS - calibration)) < radius
    # The two counters agree on the same-event opposite-charge, X and
    # scalar click, including on the frozen last-sweep geometry.
    for idx, (_, name, _, arm) in enumerate(labels):
        if name == "oblique_X" and arm == "count_matched_rotated":
            assert np.min(banks[:, idx, 6] / SHOTS) > radius
    return {
        "offers": labels,
        "shots_per_offer": SHOTS,
        "station_seeds": SEEDS,
        "simultaneous_99_probability_radius_each_joint_bin": radius,
        "independent_scalar_calibration_click_counts": reference_banks.tolist(),
        "joint_counts": banks.tolist(),
    }


def run():
    words, archive = booked_words()
    frame, host, _, booking_record = booking()
    assert (booking_record["source"], booking_record["clear_receiver"]) == PORTS
    reference = charge_readout(frame[:, 0])
    assert reference["source_minus_clear_reference_coulomb_units"] == 1
    permutation = dressed_exchange()
    code = np.stack([
        prepare(tag(vector, True), tag(host, False), permutation)
        for vector in frame.T
    ]).transpose(2, 1, 0)
    flat = code.transpose(1, 0, 2).reshape(code.shape[1], 6)
    close(flat.conj().T @ flat, np.eye(6))
    close(code[0, permutation], code[1])
    design = json.loads((HERE.parent / "collective_scalar_clock" / "design.json").read_bytes())
    measured_trace, _, _, _, _, calibration_error = ensemble(design)
    equal_pairs = np.eye(3).ravel() / sqrt(3)
    trace = np.outer(equal_pairs, equal_pairs)
    close(measured_trace, trace)
    oblique = (X + Y) / sqrt(2)
    stocks = (
        ("aligned_X", X, X),
        ("oblique_X", X, oblique),
        ("orthogonal_X", X, Y),
        ("oblique_Y", Y, oblique),
    )
    rows = []
    for sweep, word in words:
        visit, = [i for i, (edge, _) in enumerate(word) if edge == PORTS]
        prefix, suffix = local_factors(word[:visit]), local_factors(word[visit:])
        calibrated = transport(code, prefix)
        panels = {}
        for name, source, vector in stocks:
            quarter = np.kron(np.eye(3), probe_frame(vector))
            shifted = quarter @ trace @ quarter.T
            panel = compare(trace, shifted, vector, source, calibrated, prefix, suffix, permutation)
            scalar_rate = np.dot(source, vector) ** 2 / 3
            product = np.outer(source, vector)
            swap_minus = np.sum(((product - product.T) / 2) ** 2)
            close((1 - 2 * swap_minus) / 3, scalar_rate)
            for arrival in panel:
                counts = arrival["same_arrival_joint_laws"]["count_matched_rotated"][1]
                close(counts.sum(), 2 * scalar_rate / 3)
                if name == "oblique_X":
                    close([counts[1].sum(), counts[:, 0].sum(), counts[1, 0]],
                          [1/18, 1/36, 1/72])
            panels[name] = panel
        rows.append({
            "sweep": sweep,
            "archived_8_9_byte": f"{word[visit][1]:02x}",
            "booked_visit_index": visit,
            "prepared_scalar_stocks": panels,
        })
    return clean({
        "booking": booking_record,
        "archive_replay": archive,
        "trace_projector_calibration_max_residual": calibration_error,
        "charge_reference": reference,
        "joint_record_axes": [
            ["same_address_and_compensated_link", "opposite_address_and_compensated_link"],
            ["scalar_refusal", "scalar_click"],
            ["X", "other_tag"],
        ],
        "panels": rows,
        "simulated_independent_banks": observed_counts(rows),
    })


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    result = run()
    path = HERE / "receipt.json"
    if args.write:
        path.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
    else:
        verify(json.loads(path.read_bytes()), result)
    print("Weak and scalar arrival records checked at sweeps 1, 2 and 1000.")


if __name__ == "__main__":
    main()
