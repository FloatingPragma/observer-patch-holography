"""Held native clock-line tests for the pair scalar and an independent port dipole."""

import json
from math import log, sqrt
from pathlib import Path

import numpy as np

from model.candidate_laws.mamenas_visser import candidate as law
from . import scalar_lines
from .native_scalar import weights_from_sign_rate


RESULT = Path(__file__).with_name("neutral-pair-lines.json")
SPLIT = scalar_lines.SPLIT
CYCLES = scalar_lines.center_lines.CYCLES
CLAIMS = 24  # Four owners, three fits, two disjoint shot streams or terminal readers.


def fit(clock, baseline, values, cycle, scale):
    phase = 2 * np.pi * cycle * clock / scale
    basis = np.column_stack([np.cos(phase), np.sin(phase)])
    coefficients = np.linalg.lstsq(basis, values - baseline, rcond=None)[0]
    shift = basis @ coefficients
    gain = np.mean(2 * shift * (values - baseline) - shift**2)
    return int(cycle), coefficients, float(gain)


def select(clock, values, scale, cycles):
    baseline = values.mean()
    fitted = [fit(clock, baseline, values, cycle, scale) for cycle in cycles]
    return baseline, max(fitted, key=lambda x: x[2])


def held(clock, values, fitted, scale, weight_sq):
    baseline, (cycle, coefficients, training_gain) = fitted
    angle = 2 * np.pi * cycle * clock / scale
    shift = np.column_stack([np.cos(angle), np.sin(angle)]) @ coefficients
    gains = (2 * shift[:, None] * (values - baseline) - shift[:, None]**2).mean(axis=0)
    amplitude = np.linalg.norm(coefficients)
    # The pre-sweep clock and the coefficient of every future shot are predictable.
    # Use the training amplitude bound on every held shift. No conditioning on
    # future adaptive clocks, terminal words or negative bank counts is required.
    half = 2 * amplitude * sqrt(log(2 * CLAIMS / .01) * weight_sq / (2 * len(clock)))
    return {
        "training_cycles": cycle, "frequency_per_reference_visit": cycle / scale,
        "training_sinusoid_amplitude": float(amplitude), "training_mse_gain": training_gain,
        "held_mse_gains": gains.tolist(), "simultaneous_99_half_width": float(half),
        "resolved_gain_on_both_held_streams": bool(np.min(gains) > half),
    }


def measure(owner):
    clock_port, visits, _ = scalar_lines.observations(owner)
    clock = np.r_[0.0, visits[:-1]]  # the time known before that sweep's measurements
    scale = visits[SPLIT - 1]
    words = np.frombuffer(bytes.fromhex(owner["banks_hex"]), dtype="u1").reshape(1000, 33)
    sectors = (owner["sector_word"] >> np.arange(12)) & 1
    seams = [k for k, (u, v) in enumerate(law.LABELLING) if sectors[u] == sectors[v]]
    shots = np.unpackbits(words[:, seams, None], axis=2, bitorder="little")
    odd_even = np.column_stack([shots[:, :, i::2].mean(axis=(1, 2)) for i in range(2)])
    scalar, antisymmetric, _ = weights_from_sign_rate(odd_even)
    # The inferred scalar and antisymmetric weights are affine functions of
    # one measured quantity. Their centred Fourier responses are collinear.
    np.testing.assert_allclose(scalar - scalar.mean(axis=0),
                               -2 / 3 * (antisymmetric - antisymmetric.mean(axis=0)), atol=1e-14)
    scalar_fit = select(clock[:SPLIT], scalar[:SPLIT, 0], scale, CYCLES)
    scalar_result = held(clock[SPLIT:], scalar[SPLIT:], scalar_fit, scale, (4 / 9) / (4 * len(seams)))

    raw = np.frombuffer(bytes.fromhex(owner["clicks_hex"]), dtype="<u2").reshape(1000, 2)
    bits = ((raw[:, :, None] >> np.arange(12)) & 1)
    vectors, _ = law.port_vectors()
    directions = vectors / np.abs(vectors).sum(axis=0)
    np.testing.assert_allclose(directions.sum(axis=0), 0, atol=1e-15)
    dipoles = bits @ directions
    fits = [select(clock[:SPLIT], dipoles[:SPLIT, 0, a], scale, CYCLES) for a in range(3)]
    axis = max(range(3), key=lambda a: fits[a][1][2])
    dipole = dipoles[:, :, axis]
    weight_sq = float(directions[:, axis] @ directions[:, axis])
    independent = held(clock[SPLIT:], dipole[SPLIT:], fits[axis], scale, weight_sq)
    same_frequency = select(clock[:SPLIT], dipole[:SPLIT, 0], scale, [scalar_fit[1][0]])
    coupled = held(clock[SPLIT:], dipole[SPLIT:], same_frequency, scale, weight_sq)

    ref = 0.2 + .15 * np.cos(2 * np.pi * 24 * clock / scale + .7)
    ref_fit = select(clock[:SPLIT], ref[:SPLIT], scale, CYCLES)
    check = held(clock[SPLIT:], np.column_stack([ref, ref])[SPLIT:], ref_fit, scale, weight_sq)
    assert check["training_cycles"] == 24 and check["resolved_gain_on_both_held_streams"]
    flat = np.zeros((1000, 2))
    flat_fit = select(clock[:SPLIT], flat[:SPLIT, 0], scale, CYCLES)
    assert not held(clock[SPLIT:], flat[SPLIT:], flat_fit, scale, weight_sq)["resolved_gain_on_both_held_streams"]
    return {
        "row": owner["reported_row"], "clock_port": clock_port, "same_sector_internal_seams": len(seams),
        "reference_visits_at_split": float(scale), "selected_dipole_axis": int(axis),
        "pair_scalar": scalar_result, "port_dipole": independent,
        "port_dipole_at_pair_scalar_frequency": coupled,
    }


def run():
    owners = scalar_lines.recorded_owners()
    result = [measure(owner) for owner in owners]
    channels = ["pair_scalar", "port_dipole", "port_dipole_at_pair_scalar_frequency"]
    return {
        "source": "Original shared-sign bytes and terminal click words at the center and its three neighbours, 1000 sweeps per owner. No interventions or mass anchors.",
        "discovery_sweeps": [1, SPLIT], "held_sweeps": [SPLIT + 1, 1000],
        "training_cycles_inclusive": [int(CYCLES[0]), int(CYCLES[-1])],
        "original_same_sector_shared_signs": 8000 * sum(r["same_sector_internal_seams"] for r in result),
        "original_terminal_reader_bits": 1000 * len(owners) * 12 * 2,
        "resolved_clocks_by_readout": {c: sum(r[c]["resolved_gain_on_both_held_streams"] for r in result) for c in channels},
        "controls": "24-cycle injected reference recovers frequency and passes on all four clocks. Constant input fails on all four.",
        "owners": result,
    }


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    out = json.dumps(run(), indent=2, allow_nan=False) + "\n"
    if args.write:
        RESULT.write_text(out)
    else:
        print(out, end="")
