"""Time the LDC phase readouts with a separate clock at the source observer."""

import argparse
from hashlib import sha256
import json
from pathlib import Path
import subprocess

import numpy as np
from scipy.linalg import expm

from .attachments import GAIN, GAPS, hand_chip
from .carried_hand import HERE

OUT = HERE / "observer-readout.json"
FIXTURE = "l202-4293383343"
SHOTS = 1 << 20
BUDGET = .005


def read_trial(ldc, fixture, deposited):
    data = subprocess.check_output(["node", "tools/birth-herald.mjs", "--trial", fixture], cwd=ldc)
    trial = json.loads(data)
    assert trial == deposited[fixture]
    return trial


def sample_clock(rng, exposures):
    h, preparations = hand_chip()
    return rng.binomial(SHOTS, [[abs((expm(-1j * t * h) @ v)[0])**2 for v in preparations]
                                for t in exposures + .29])


def decode_clock(counts):
    x, y = np.moveaxis(counts / SHOTS - 1 / 6, 2, 0)
    angle = np.unwrap(np.angle(x + 1j * y), axis=0)
    times = (angle - angle[0]) / np.array(GAPS)
    epsilon = np.sqrt(np.log(2 * counts.size / BUDGET) / (2 * SHOTS))
    half_angle = np.arcsin(np.sqrt(2) * epsilon / GAIN)
    step = np.diff(angle, axis=0)
    if not (step.size and np.all(step > 2 * half_angle) and np.all(step + 2 * half_angle < np.pi)):
        raise ValueError("Clock phase lift is unresolved between consecutive appointments")
    return times, 2 * half_angle / np.array(GAPS)


def phase_panel(journal, branch):
    counts = np.array([[row[key]["hits"][branch] for key in ("clock_x", "clock_y")]
                       for row in journal])
    n = counts.sum(axis=2)
    eps = np.sqrt(2 * np.log(2 * 250000 / BUDGET) / n)
    signs = (counts[:, :, 0] - counts[:, :, 1]) / n
    return counts, signs, np.linalg.norm(eps, axis=1)


def compare_phase(journal, time, time_radius):
    counts, signs, signal_error = phase_panel(journal, 0)
    circle = signs[:, 0] + 1j * signs[:, 1]
    assert np.min(abs(circle) - signal_error) > 0
    error = np.arcsin(signal_error / abs(circle))
    # The Wasm apparatus declares a six-radian-per-exposure-unit band.
    # Every successive observer interval, including its error, resolves a lift.
    assert np.all(6 * (np.diff(time) + 2 * time_radius) + error[:-1] + error[1:] < np.pi)
    phase = -np.unwrap(np.angle(circle))
    elapsed_phase = phase - phase[0]
    width = error + error[0]
    frequency = elapsed_phase[-1] / time[-1]
    interval = [(elapsed_phase[-1] - width[-1]) / (time[-1] + time_radius),
                (elapsed_phase[-1] + width[-1]) / (time[-1] - time_radius)]
    # The endpoints calibrate a line. All interior events test it using
    # the same uncertainty budget and no programmed elapsed times.
    phase_limits = width + max(interval) * time_radius
    assert np.all(abs(elapsed_phase[1:-1] - frequency * time[1:-1]) <= phase_limits[1:-1])
    return counts, elapsed_phase, frequency, interval


def reference_instrument():
    """Independent explicit two-arm detector on the declared one-cell guide."""
    h, _ = hand_chip()
    uniform = np.ones(len(h)) / np.sqrt(len(h))
    values, vectors = np.linalg.eigh(h)
    compact = vectors[:, np.isclose(values, 3)][:, 0]
    # A coherent control recombines the equal-charge arms in terminal X/Y.
    # The unmeasured arm label survives in the same two-dimensional control.
    total = np.zeros((2 * len(h), 2 * len(h)))
    total[:len(h), :len(h)] = h
    total[len(h):, len(h):] = h
    ket = np.r_[uniform, compact] / np.sqrt(2)
    # Read the branch in a common orbital mode by undoing the matched
    # preparation on the compact branch before recombining the arms.
    rotation = np.eye(len(h)) - 2 * np.outer((compact - uniform) / np.sqrt(2),
                                            (compact - uniform) / np.sqrt(2))
    assert np.linalg.norm(rotation @ compact - uniform) < 2e-14
    x = np.array([[0, 1], [1, 0]])
    y = np.array([[0, -1j], [1j, 0]])
    output = []
    for t in (0., .25, .5, 1., 4.):
        probabilities = []
        for shift in (0., 5.):
            state = expm(-1j * t * (total + shift * np.eye(len(total)))) @ ket
            state[len(h):] = rotation @ state[len(h):]
            probabilities.append([(1 + np.vdot(state, np.kron(axis, np.eye(len(h))) @ state).real) / 2
                                  for axis in (x, y)])
        np.testing.assert_allclose(probabilities[0], probabilities[1], rtol=0, atol=1e-13)
        np.testing.assert_allclose(probabilities[0],
                                   (1 + np.array([np.cos(3 * t), -np.sin(3 * t)])) / 2, atol=1e-13)
        output.append({"exposure": t, "x_y_plus_probabilities": np.round(probabilities[0], 12).tolist(),
                       "same_x_y_plus_probabilities_after_common_5_unit_shift": True})
    return output


def run(ldc):
    raw = (ldc / "docs/LSS/data/birth-herald.json").read_bytes()
    deposited = {trial["id"]: trial for trial in json.loads(raw)["runs"]}
    selected = read_trial(ldc, FIXTURE + "-source-herald", deposited)
    untreated = read_trial(ldc, FIXTURE + "-none-unheralded", deposited)
    assert selected["source"] == untreated["source"] == 1431127786
    journal = selected["journal"]
    assert [r["cut"] for r in journal] == list(range(17))
    rng = np.random.default_rng(2026120345)
    # Only this acquisition sees the exposures. The reducer receives detector
    # counts and event IDs, including on a deliberately irregular control.
    booked = np.array([r["time"] for r in journal])
    counts = sample_clock(rng, booked)
    times, radius = decode_clock(counts)
    np.testing.assert_allclose(times[:, 0], times[:, 1], atol=radius.sum(), rtol=0)

    irregular = booked.copy()
    irregular[1::2] -= .1
    test_counts = sample_clock(rng, irregular)
    recovered, control_radius = decode_clock(test_counts)
    assert np.all(abs(recovered - irregular[:, None]) <= control_radius[None, :])
    assert np.all(abs(recovered[1::2, 1] - booked[1::2]) > control_radius[1])

    # The fast mode determines the frequency. The slow mode is a held clock
    # comparison with a separately recorded set of detector outcomes.
    phase_counts, phase, frequency, interval = compare_phase(journal, times[:, 1], radius[1])
    _, _, slow_frequency, slow_interval = compare_phase(journal, times[:, 0], radius[0])
    assert interval[0] <= slow_frequency <= interval[1]
    assert slow_interval[0] <= frequency <= slow_interval[1]
    _, untreated_signs, untreated_errors = phase_panel(untreated["journal"], 2)
    assert (np.linalg.norm(untreated_signs[0]) - untreated_errors[0] >
            np.linalg.norm(untreated_signs[-1]) + untreated_errors[-1])
    placement = np.array([r["position"]["hits"][0] for r in journal], dtype=int)
    assert np.all(placement[:, 1:] == 0)
    escape_bound = 1 - (.01 / len(placement))**(1 / placement[:, 0].min())
    guide = selected["branch_readings"][0]
    assert max(guide["energy_interval"][0], interval[0]) <= min(guide["energy_interval"][1], interval[1])
    return {"scope": "Observer hand and actual Wasm detector receipts on the same commissioned booking. "
                     "The native primary journal does not provide the hand outcomes.",
            "fixture": FIXTURE, "clock_owner": selected["source"], "partner": selected["partner"],
            "wasm_deposit_sha256": sha256(raw).hexdigest(), "clock_shots_per_quadrature": SHOTS,
            "elapsed_halfwidth_by_slow_and_fast_modes": radius.tolist(),
            "frequency_using_fast_observer_hand": frequency, "joint_99pct_frequency_interval": interval,
            "frequency_using_slow_observer_hand": slow_frequency, "slow_comparison_interval": slow_interval,
            "independent_seam_energy_against_guide_reference": guide["energy"],
            "guide_reference_energy_interval": guide["energy_interval"],
            "joint_99pct_per_cut_escape_upper_bound": float(escape_bound),
            "appointment_records": [
                {"event_in_fixture": row["cut"], "observer_counts_by_mode_and_quadrature": c.tolist(),
                 "observer_elapsed_by_mode": t.tolist(), "phase_x_y_counts_plus_then_minus": readings.tolist(),
                 "phase_advance_radians": float(phi), "position_counts_home_partner_exterior": pos.tolist(),
                 "unheralded_return_x_y": background.tolist()}
                for row, c, t, readings, phi, pos, background in
                zip(journal, counts, times, phase_counts, phase, placement, untreated_signs, strict=True)],
            "nonuniform_clock_control": {"raw_counts": test_counts.tolist(), "decoded_elapsed": recovered.tolist()},
            "explicit_coherent_guide_reference_control": reference_instrument()}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--ldc", type=Path, required=True, help="Original archived collider checkout used by the clock assay")
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    result = json.dumps(run(args.ldc.resolve()), indent=2, allow_nan=False) + "\n"
    if args.write:
        OUT.write_text(result)
    else:
        assert OUT.read_text() == result, "Stored observer readout differs"
    print("Level 202 observer-owned clock and Wasm phase readouts verified.")
