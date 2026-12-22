"""Join both retained signs, signed charge, link, scalar flag and the original X tag."""

import argparse
import json
from math import log, pi, sqrt
from pathlib import Path

import numpy as np

from ..charged_address_doublet.__main__ import LINK, RIGHT_LOAD, clean, close, prepare
from ..collective_scalar_clock.__main__ import ensemble
from ..posted_charge_memory.__main__ import GAUSS_MISMATCH, LOAD_LEFT, PORTS, booked_words, local_factors
from ..scalar_neutral_echo.__main__ import port_law, post, sharp_starts
from ..vertex_or_transient.__main__ import verify
from ..weak_scalar_record.__main__ import X, Y, chart_read, chart_write, probe_frame, read_scalar, transport
from ...lepton_search.direct_x_arrival import booking
from ...lepton_search.electron_spin_charge import charge_readout
from ...lepton_search.shared_gauge_link.__main__ import SHAPE, dressed_exchange, tag


HERE = Path(__file__).resolve().parent
RECEIPT = HERE / "receipt.json"
SHOTS = 2**20
SEEDS = (741541, 741569)
PHASE = pi / 3
SIGNS = (1, -1)
PROBES = ("no_plate", "positive_weak", "negative_weak", "total_mark")
TOTAL_MARK = (RIGHT_LOAD + LOAD_LEFT) / 2
WEAK = (RIGHT_LOAD - LOAD_LEFT) / 2
PLANES = (0, pi / 2)
RADIUS = sqrt(log(2 * len(SEEDS) * 3 * 2 * 2 * len(PROBES) * len(PLANES) * 6 / .01) / (2 * SHOTS))


def power(wave):
    return float(np.vdot(wave, wave).real)


def project(wave, flipped, sign):
    return (wave + sign * flipped) / 2


def flip(wave, code, phase=0):
    stock = chart_read(wave, code)[::-1]
    orientation = np.exp(1j * phase * np.array([-1, 1]))
    return chart_write(stock * orientation[:, None, None, None], code)


def phase_controls(wave, name):
    generators = {"no_plate": 0 * WEAK, "positive_weak": WEAK,
                  "negative_weak": -WEAK, "total_mark": TOTAL_MARK}
    return wave * np.exp(1j * PHASE * generators[name])[:, None, None]


def bare(start, charts, projectors, seam, suffix, address):
    permutation = np.arange(len(start)).reshape(SHAPE).swapaxes(0, 1).ravel()
    first_refusals = []
    second_refusals = []
    joint = []
    for idx, first_sign in enumerate(SIGNS):
        selected = project(start, start[permutation], first_sign)
        if idx:
            selected = post(selected, seam)
        first_refusals.append(power(selected[GAUSS_MISMATCH]))
        close(power(selected[RIGHT_LOAD == 1-address]), first_refusals[-1])
        accepted = selected.copy()
        accepted[GAUSS_MISMATCH] = 0
        scalar = read_scalar(accepted, charts[idx], projectors)
        row = []
        refused = 0.0
        for second_sign in SIGNS:
            recorded = project(scalar, scalar[permutation], second_sign)
            refused += power(recorded[GAUSS_MISMATCH])
            recorded[GAUSS_MISMATCH] = 0
            row.append(port_law(post(recorded, suffix), transport(charts[idx], suffix), address))
        second_refusals.append(refused)
        joint.append(row)
    results = np.asarray(joint)
    close(first_refusals, [.25, .25])
    close(second_refusals, [.125, .125])
    close(results.sum(), .25)
    close(results[:, :, 1], 0)
    return {"first_Gauss_refusal_by_sign": first_refusals,
            "second_Gauss_refusal_by_first_sign_per_offer": second_refusals,
            "completed_by_sign_pair": results.sum(axis=(2, 3, 4))}


def parity_echo(start, charts, projectors, seam, suffix, address, name, phase):
    split = flip(start, charts[0])
    rows = []
    for first_sign, code in zip(SIGNS, charts, strict=True):
        arm = project(start, split, first_sign)
        if first_sign < 0:
            arm = post(arm, seam)
        operated = phase_controls(read_scalar(arm, code, projectors), name)
        moved = flip(operated, code, phase)
        terminal = transport(code, suffix)
        rows.append([port_law(post(project(operated, moved, sign), suffix), terminal, address)
                     for sign in SIGNS])
    laws = np.array(rows)
    close(laws.sum(), 1)
    close(laws[:, :, 0], laws[:, :, 1])
    return laws


def independent_overlap(starts, code, projectors, name):
    cuts = [chart_read(phase_controls(read_scalar(start, code, projectors), name), code)[i]
            for i, start in enumerate(starts)]
    return np.vdot(*cuts)


def count(rng, laws, gamma, phase):
    compare = np.exp(-1j * phase) * gamma
    forecast = (1 - compare.real) / 2
    # Sample the selected quadrature on separate sharp address preparations.
    reference_plus = rng.binomial(SHOTS, np.clip(1 - forecast, 0, 1))
    distribution = np.clip(laws.ravel(), 0, 1)
    counts = rng.multinomial(SHOTS, distribution / distribution.sum()).reshape(laws.shape)
    reversal = counts[0, 1] + counts[1, 0]
    measured = np.array([reversal.sum(), counts[:, :, 1].sum(), reversal[1, 1, 0]]) / SHOTS
    expected = [forecast, .5, laws[0, 1, 1, 1, 0] + laws[1, 0, 1, 1, 0]]
    assert np.max(abs(measured-expected)) < RADIUS
    assert abs(reference_plus / SHOTS - (1 - forecast)) < RADIUS
    assert abs(measured[0] - (1 - reference_plus / SHOTS)) < 2 * RADIUS
    if expected[2] > 2 * RADIUS:
        assert measured[2] > RADIUS
    return {"reference_plus": reference_plus, "counts_by_signs_address_flag_tag": counts.tolist()}


def panel(word, frames, trace, shifted, spectator, rngs):
    idx, = [i for i, (pair, _) in enumerate(word) if pair == PORTS]
    seam = local_factors(word[idx:idx+1])
    suffix = local_factors(word[idx+1:])
    code = transport(frames, local_factors(word[:idx]))
    charts = (code, transport(code, seam))
    starts = sharp_starts(code, spectator)
    experiments = []
    for name_scalar, second in (("matched", trace), ("rotated", shifted)):
        projectors = np.stack((trace, second))
        for i, start in enumerate(starts):
            reference = chart_read(read_scalar(start, code, projectors), code)
            close(power(reference[..., 1]), 1/6)
            initial = 1 - 2*i
            close(power(flip(start, code)[(RIGHT_LOAD == 1-i) & (LINK == 1-i)]), 1)
            control = bare(start, charts, projectors, seam, suffix, i)
            for name_probe in PROBES:
                gamma = independent_overlap(starts, code, projectors, name_probe)
                expected = 1 if name_scalar == "matched" else 7/9
                rotation = {"no_plate": 0, "positive_weak": PHASE, "negative_weak": -PHASE, "total_mark": 0}
                close(gamma, expected * np.exp(1j * rotation[name_probe]))
                for phase in PLANES:
                    laws = parity_echo(start, charts, projectors, seam, suffix, i, name_probe, phase)
                    forecast = (1 - (gamma * np.exp(-1j * phase)).real) / 2
                    reversal = laws[0, 1] + laws[1, 0]
                    close(reversal.sum(), forecast)
                    if name_probe == "no_plate" and phase == 0 and name_scalar == "rotated":
                        close(reversal[1, 1, 0], 1/144)
                    experiments.append({
                        "preparation": name_scalar, "signed_step_to_opposite_address": initial,
                        "plate": name_probe, "second_sign_phase": phase,
                        "sharp_overlap": [gamma.real, gamma.imag], "reversal_probability": forecast,
                        "bare_Gauss_checked_control": control,
                        "simulated_banks": [count(rng, laws, gamma, phase) for rng in rngs],
                    })
    return {"seam": f"{word[idx][1]:02x}", "comparisons": experiments}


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
    rotated = np.kron(np.eye(3), probe_frame(spectator))
    rngs = [np.random.default_rng(seed) for seed in SEEDS]
    panels = [{"sweep": date, **panel(word, code, trace, rotated @ trace @ rotated.T, spectator, rngs)}
              for date, word in words]
    return clean({"archive": archive, "booking": record, "charge_reference": charge,
                  "trace_calibration_residual": mismatch, "phase_plate_angle": PHASE, "bank_seeds": SEEDS,
                  "shots_per_bank_and_setting": SHOTS, "simultaneous_99_probability_radius": RADIUS,
                  "panels": panels})


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    arguments = parser.parse_args()
    result = run()
    if arguments.write:
        RECEIPT.write_text(json.dumps(result, separators=(",", ":"), allow_nan=False) + "\n")
    else:
        verify(json.loads(RECEIPT.read_bytes()), result)
    print("Verified retained scalar signs and compensated address records.")
