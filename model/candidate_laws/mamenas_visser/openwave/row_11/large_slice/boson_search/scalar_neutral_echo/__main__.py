"""Read neutral weak and total-mark phase on the held compensated scalar echo."""

import argparse
import json
from math import log, pi, sqrt
from pathlib import Path

import numpy as np

from ..charged_address_doublet.__main__ import RIGHT_LOAD, clean, close, prepare
from ..collective_scalar_clock.__main__ import ensemble
from ..posted_charge_memory.__main__ import LOAD_LEFT, PORTS, apply, booked_words, local_factors
from ..vertex_or_transient.__main__ import verify
from ..weak_scalar_record.__main__ import X, Y, charge_pulse, chart_write, probe_frame, read_scalar, receive, transport
from ...lepton_search.direct_x_arrival import booking
from ...lepton_search.electron_spin_charge import charge_readout
from ...lepton_search.shared_gauge_link.__main__ import dressed_exchange, tag


HERE = Path(__file__).resolve().parent
RECEIPT = HERE / "receipt.json"
ANGLE = pi/3
SHOTS = 2**20
SEEDS = (403199, 403211)
ARMS = ("matched", "rotated", "coherent_undo", "posted_charge_only")
TOTAL_MARK = (RIGHT_LOAD + LOAD_LEFT)/2
RADIUS = sqrt(log(2*len(SEEDS)*3*2*(4*2+len(ARMS)*8)/.01)/(2*SHOTS))


def post(wave, suffix):
    return apply(wave.reshape(len(wave), -1), suffix).reshape(wave.shape)


def echo(wave, code, prefix, permutation, pair, arm):
    if arm == "posted_charge_only":
        return read_scalar(wave, code, pair)
    split = charge_pulse(wave, prefix, permutation, pi/4)
    operated = read_scalar(split, code, pair)
    if arm == "coherent_undo":
        operated = read_scalar(operated, code, pair)
    return charge_pulse(operated, prefix, permutation, -pi/4)


def sharp_starts(code, spectator):
    starts = []
    for address in (0, 1):
        prepared = np.zeros((2, 3, 3, 2), dtype=complex)
        prepared[address, ..., 0] = np.outer(X, spectator)
        starts.append(chart_write(prepared, code))
    return starts


def power(wave):
    return float(np.vdot(wave, wave).real)


def port_law(wave, terminal, address):
    norm = power(wave)
    if norm < 1e-24:
        return np.zeros((2, 2, 2))
    return norm*receive(wave/sqrt(norm), terminal, address)


def read_ports(wave, generator, terminal, address):
    pulsed = np.exp(1j*ANGLE*generator)[:, None, None]*wave
    return np.array([port_law((wave+sign*pulsed)/2, terminal, address) for sign in (1, -1)])


def reference_rates(sharp, weak, total):
    returned = [np.exp(1j*ANGLE*g)[:, None, None]*sharp for g in (weak, total, weak+total, total-weak)]
    return np.array([[power((sharp+wave)/2), power((sharp-1j*wave)/2)] for wave in returned])


def norm_form(output, weak, total, opposite):
    generators = (weak, total)
    responses = [g[:, None, None]*output for g in generators]
    form = np.array([[np.vdot(v, w).real for w in responses] for v in responses])
    cross = (2*opposite-1)/4
    close(form, [[.25, cross], [cross, .25]])
    return form


def sample(sharp_references, p, laws, rngs):
    records = []
    for rng in rngs:
        counts = rng.binomial(SHOTS, np.clip(sharp_references, 0, 1))
        assert np.max(abs(counts/SHOTS-sharp_references)) < RADIUS
        changed = rng.binomial(SHOTS, np.clip(p, 0, 1))
        assert abs(changed/SHOTS-p) < RADIUS
        joint = []
        for mode, active_address in enumerate((1, 0)):
            flat = np.clip(laws[mode].ravel(), 0, 1)
            observations = rng.multinomial(SHOTS, flat/flat.sum()).reshape(laws[mode].shape)
            observed = observations[1].sum()/SHOTS
            fraction = changed/SHOTS
            dark = 1-counts[active_address, mode+2, 0]/SHOTS
            if mode == 1:
                fraction = 1-fraction
            lower = max(0, fraction-RADIUS)*max(0, dark-RADIUS)
            upper = min(1, fraction+RADIUS)*min(1, dark+RADIUS)
            assert abs(observed-laws[mode, 1].sum()) < RADIUS
            assert lower-RADIUS <= observed <= upper+RADIUS
            joint.append({
                "bright_dark_by_address_flag_and_X_counts": observations.tolist(),
                "dark_rate": observed,
                "forecast_from_separate_sharp_and_echo_counts": [lower, upper],
            })
        records.append({"sharp_phase_reference_counts": counts.tolist(),
                        "echo_opposite_address_before_neutral_probe": changed,
                        "neutral_count_batches": joint})
    return records


def panel(word, frames, pair, spectator, permutation, rngs):
    index, = [idx for idx, (edge, _) in enumerate(word) if edge == PORTS]
    prefix, suffix = local_factors(word[:index]), local_factors(word[index:])
    calibrated = transport(frames, prefix)
    terminal = transport(calibrated, suffix)
    starts = sharp_starts(calibrated, spectator)
    terminal_starts = [post(start, suffix) for start in starts]
    rows = []
    for address, start in enumerate(starts):
        weak = (1-2*address)*(RIGHT_LOAD-LOAD_LEFT)/2
        references = np.array([reference_rates(sharp, weak, TOTAL_MARK)
                               for sharp in terminal_starts[::1-2*address]])
        slope = np.sin(ANGLE/2)**2
        close(1-references[:, 2:, 0], [[0, slope], [slope, 0]])
        close(references[:, :2, 1], [[.25, .75], [.75, .75]])
        direct = post(charge_pulse(start, prefix, permutation, pi/2), suffix)
        close(receive(direct, terminal, address)[1, 0, 0], 1)
        controls = {}
        for arm in ARMS:
            projectors = np.stack((pair[0], pair[0] if arm == "matched" else pair[1]))
            identified = read_scalar(start, calibrated, projectors)
            close(power(identified[..., 1]), 1/6)
            output = post(echo(start, calibrated, prefix, permutation, projectors, arm), suffix)
            direct_law = receive(output, terminal, address)
            opposite = float(direct_law[1].sum())
            close(opposite, 1/9 if arm == "rotated" else 0)
            form = norm_form(output, weak, TOTAL_MARK, opposite)
            modes = np.array([read_ports(output, TOTAL_MARK+sign*weak, terminal, address)
                              for sign in (1, -1)])
            close(modes.sum(axis=1), [direct_law]*2)
            close([modes[0, 1, 0], modes[1, 1, 1]], 0)
            close([modes[0, 1].sum(), modes[1, 1].sum()], slope*np.array([opposite, 1-opposite]))
            records = sample(references, opposite, modes, rngs)
            joint_rate = modes[0, 1, 1, 1, 0]
            close(joint_rate, 1/288 if arm == "rotated" else 0)
            for bank in records:
                counts = bank["neutral_count_batches"][0]["bright_dark_by_address_flag_and_X_counts"]
                observed_joint_rate = counts[1][1][1][0]/SHOTS
                assert abs(observed_joint_rate-joint_rate) < RADIUS
                if arm == "rotated":
                    assert observed_joint_rate > RADIUS
            controls[arm] = {"neutral_norm_form": form, "echo_record_probabilities": direct_law,
                             "equal_and_reversed_neutral_records": modes, "simulated_banks": records}
        rows.append({"start_right_load": address, "reference_laws": references, "arms": controls})
    return {"archive_seam_byte": f"{word[index][1]:02x}", "directions": rows}


def run():
    words, archive = booked_words()
    frame, host, _, record = booking()
    assert (record["source"], record["clear_receiver"]) == PORTS
    charge_reference = charge_readout(frame[:, 0])
    assert charge_reference["source_minus_clear_reference_coulomb_units"] == 1
    permutation = dressed_exchange()
    code = np.stack([prepare(tag(axis, True), tag(host, False), permutation)
                     for axis in frame.T]).transpose(2, 1, 0)
    close(code[0, permutation], code[1])
    design = json.loads((HERE.parent / "collective_scalar_clock" / "design.json").read_bytes())
    trace, _, _, _, _, mismatch = ensemble(design)
    spectator = (X+Y)/sqrt(2)
    rotated = np.kron(np.eye(3), probe_frame(spectator))
    pair = trace, rotated@trace@rotated.T
    rngs = [np.random.default_rng(seed) for seed in SEEDS]
    panels = [{"sweep": day, **panel(word, code, pair, spectator, permutation, rngs)} for day, word in words]
    return clean({"booking": record, "archive": archive, "charge_reference": charge_reference,
                  "trace_calibration_residual": mismatch,
                  "neutral_probe_angle": ANGLE, "simultaneous_99_probability_radius": RADIUS,
                  "shots_per_setting": SHOTS, "bank_seeds": SEEDS, "panels": panels})


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    result = run()
    if args.write:
        RECEIPT.write_text(json.dumps(result, separators=(",", ":"), allow_nan=False) + "\n")
    else:
        verify(json.loads(RECEIPT.read_bytes()), result)
    print("Verified independently calibrated neutral forecasts on the held compensated scalar echo.")
