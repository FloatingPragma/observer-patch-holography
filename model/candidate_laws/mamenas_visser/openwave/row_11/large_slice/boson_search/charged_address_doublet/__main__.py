"""Test charged-address closure and compare coherent versus recorded parity."""

import argparse
import json
from math import log, pi, sqrt
from pathlib import Path

import numpy as np

from ..vertex_or_transient.__main__ import verify
from ...lepton_search.direct_x_arrival import booking, signed_generator, work
from ...lepton_search.electron_spin_charge import charge_readout
from ...lepton_search.shared_gauge_link.__main__ import (
    LEVELS, SHAPE, STOCK, TOL, dressed_exchange, local_turn, ready, tag,
)


RECEIPT = Path(__file__).with_name("receipt.json")
RIGHT_LOAD = np.broadcast_to(STOCK[None, :, None], SHAPE).ravel()
LINK = np.broadcast_to(LEVELS, SHAPE).ravel()
LINK_ONE = LINK == 1
READER_TAGS = ("left", "right", "real_superposition", "oriented_superposition")
LAUNCHES = np.array([[1, 0], [0, 1], [1/sqrt(2), 1/sqrt(2)], [1/sqrt(2), 1j/sqrt(2)]]).T


def power(waves):
    return np.sum(abs(waves)**2, axis=0)


def close(actual, expected):
    np.testing.assert_allclose(actual, expected, atol=TOL, rtol=0)


def prepare(mark, clear, permutation):
    left = ready(mark, clear).ravel()
    return np.column_stack((left, left[permutation]))


def post(columns, turn):
    return np.column_stack([local_turn(u.reshape(SHAPE), turn).ravel() for u in columns.T])


def fractional(columns, perm, angle):
    # Keep both exchange parities coherent. This is a supplied operation.
    return np.cos(angle)*columns - 1j*np.sin(angle)*columns[perm]


def phase(columns, angle=pi/2):
    # A separately controlled phase plate at the two compensated electric levels.
    return np.exp(-1j*angle*(1 - 2*LINK))[:, None]*columns


def escape(code, output):
    return power(output - code@(code.conj().T@output))


def overlap_power(a, b):
    return abs(a.conj().T@b)**2


def charge_samples(rngs, shots, reference, right_load, radius):
    mark = reference["dark_probabilities_original_mark"]
    clear = reference["dark_probabilities_fresh_clear_reference"]
    rates = np.asarray(clear) + np.asarray(right_load)[..., None]*(np.asarray(mark)-clear)
    counts = np.stack([rng.binomial(shots, rates) for rng in rngs])
    assert np.max(abs(counts/shots-rates)) <= radius
    estimates = 3 * (counts[..., 0] - counts[..., 1]) / (shots*reference["clock_gain"])
    changes = estimates[..., 1] - estimates[..., 0]
    interval = 12*radius/reference["clock_gain"]
    assert interval < .5
    np.testing.assert_array_less(abs(changes - [1, -1]), interval)
    return {"offered_rates_forward_and_reverse": rates.tolist(),
            "dark_counts_by_bank_direction_before_after_offer": counts.tolist(),
            "signed_steps_by_bank": changes.round(12).tolist(),
            "simultaneous_charge_step_margin": round(interval, 12)}


def weak_algebra(code, perm):
    # Differentiate the supplied exchange pulse and local phase in this chart.
    slot_x = code[perm]
    slot_y = phase(phase(code, -pi/4)[perm], pi/4)
    slot_z = (1 - 2*LINK)[:, None]*code
    close([escape(code, slot) for slot in (slot_x, slot_y, slot_z)], 0)
    x, y, z = [code.conj().T@slot for slot in (slot_x, slot_y, slot_z)]
    for a, b, c in ((x, y, z), (y, z, x), (z, x, y)):
        close((a@b-b@a)/(2j), c)
    q = code.conj().T@(RIGHT_LOAD[:, None]*code)
    charge_gain = (x-1j*y)/2
    charge_loss = (x+1j*y)/2
    close(q@charge_gain-charge_gain@q, charge_gain)
    close(q@charge_loss-charge_loss@q, -charge_loss)
    return {"charge_gain_power_by_terminal_and_launch": abs(charge_gain)**2,
            "charge_loss_power_by_terminal_and_launch": abs(charge_loss)**2}


def compare(mark, clear, y, perm, record, angle):
    code = prepare(mark, clear, perm)
    launches = code@LAUNCHES
    x_half = fractional(code, perm, pi/2)
    close(code.conj().T@code, np.eye(2))
    # The independent electric-level and local charge readers agree, and
    # both launches have the same pair of Gauss readings, (1, 0).
    left_load = np.broadcast_to(STOCK[:, None, None], SHAPE).ravel()
    close(power((left_load + LINK - 1)[:, None]*code), 0)
    close(power((RIGHT_LOAD - LINK)[:, None]*code), 0)
    close(power(LINK_ONE[:, None]*code), [0, 1])
    close(power(RIGHT_LOAD[:, None]*code), [0, 1])
    close(power(RIGHT_LOAD[:, None]*x_half), [1, 0])
    # Independent calibration of the plate uses the two link-level offers.
    close(code.conj().T@phase(code), np.diag([-1j, 1j]))

    panels = []
    for count in range(9):
        turn = work.lab.sim.rotation(record["source"], record["clear_receiver"], count)
        transported = prepare(turn@mark, turn@clear, perm)
        inherited = post(launches, turn)
        fract = post(fractional(launches, perm, angle), turn)
        p_ordinary = power((post(phase(launches), turn) - phase(inherited))/2)
        xy = post(fractional(phase(launches), perm, pi/2), turn)
        yx = post(phase(fractional(launches, perm, pi/2)), turn)
        p_dark = power((xy-yx)/2)
        p_light = power((xy+yx)/2)
        leakage = [max(escape(transported, read)) for read in (inherited, fract, xy, yx)]
        close(leakage, 0)
        close(p_ordinary, 0)
        close(p_dark, 1)
        close(p_light, 0)
        half = post(x_half, turn)
        signed = overlap_power(transported, half)
        local_reads = [power(RIGHT_LOAD[:, None]*read) for read in (code, post(code, turn), half)]
        close(local_reads, [[0, 1], [0, 1], [1, 0]])
        close([max(power((RIGHT_LOAD-LINK)[:, None]*read)) for read in (inherited, fract, half)], 0)
        close(signed, [[0, 1], [1, 0]])
        y_control = post(fractional(prepare(y, clear, perm)[:, :1], perm, pi/2), turn)
        close(overlap_power(transported[:, 1:], y_control), 0)
        blank = post(fractional(ready(clear, clear).reshape(-1, 1), perm, pi/2), turn)
        close(power(RIGHT_LOAD[:, None]*blank), 0)
        panels.append({"max_escape_probabilities": leakage,
                       "ordinary_dark": p_ordinary, "supplied_dark": p_dark,
                       "supplied_light": p_light, "registered_X_receipt_by_terminal_and_launch": signed,
                       "right_load_by_launch_before_posted_and_half_turn": local_reads,
                       "Y_in_X_receiver_probability": float(overlap_power(transported[:, 1:], y_control).item()),
                       "blank_mark_probability": float(power(RIGHT_LOAD[:, None]*blank).item())})

    turn = work.lab.sim.rotation(record["source"], record["clear_receiver"],
                                 record["posted_negatives"])
    # Keep both outcome labels. The actual sign-negative preparation gets
    # the posted service. For either sign, any terminal POVM sees the
    # same unnormalized density for the two orthogonal launches.
    distinct_launches = [np.outer(u, u.conj()) for u in code.T]
    close(np.linalg.norm(distinct_launches[0] - distinct_launches[1], ord="fro"), sqrt(2))
    recorded = []
    for sign in (1, -1):
        arm = (code + sign*code[perm])/2
        if sign < 0:
            arm = post(arm, turn)
        left, right = arm.T
        delta = np.linalg.norm(np.outer(left, left.conj()) - np.outer(right, right.conj()))
        close(delta, 0)
        close(power(arm), [.5, .5])
        close(power(RIGHT_LOAD[:, None]*arm), [.25, .25])
        recorded.append({"retained_parity": sign, "offer_probability_for_left_and_right": power(arm),
                         "right_load_probability_for_left_and_right": power(RIGHT_LOAD[:, None]*arm),
                         "unnormalized_density_difference_frobenius": float(delta)})

    first = fractional(code[:, :1], perm, angle)
    inverse = fractional(first, perm, -angle)
    copied = sum(power(RIGHT_LOAD[:, None]*fractional((LINK == level)[:, None]*first, perm, -angle))
                 for level in LEVELS)
    puts_right = float(power((RIGHT_LOAD*LINK_ONE)[:, None]*first).item())
    restored_right = float(power(RIGHT_LOAD[:, None]*inverse).item())
    copied_right = float(copied.item())
    close([puts_right, restored_right, copied_right], [np.sin(angle)**2, 0, np.sin(2*angle)**2/2])
    return panels, recorded, {"right_charge_and_plus_flux_after_fractional": puts_right,
                              "right_charge_after_coherent_reversal": restored_right,
                              "right_charge_after_flux_copy_and_reversal": copied_right}, weak_algebra(code, perm)


def clean(value):
    if isinstance(value, dict):
        return {key: clean(item) for key, item in value.items()}
    if isinstance(value, (tuple, list, np.ndarray)):
        return [clean(item) for item in value]
    if isinstance(value, (float, np.floating)):
        return round(float(value), 12)
    return value


def run():
    frame, clear, turn, record = booking()
    x, y = frame[:, 0], frame[:, 1]
    eigenphase, _ = signed_generator(record, turn)
    # A nonzero archived calibration sets the plate angle on a fresh copy.
    angle = (eigenphase[-1] - eigenphase[0])/2
    assert 0 < angle < pi/4
    panels, recorded, echo, weak = compare(tag(x, True), tag(clear, False), tag(y, True),
                                           dressed_exchange(), record, angle)
    assert all(clean(panel) == clean(panels[0]) for panel in panels)
    reference = charge_readout(x)
    assert reference["source_minus_clear_reference_coulomb_units"] == 1
    shots = 2**20
    seeds = [18_109, 20_210]
    rngs = [np.random.default_rng(seed) for seed in seeds]
    selected = panels[record["posted_negatives"]]
    rates = np.concatenate(([selected["ordinary_dark"][0], selected["supplied_dark"][0]],
                            list(echo.values()), [recorded[0]["right_load_probability_for_left_and_right"][0],
                                                  recorded[1]["right_load_probability_for_left_and_right"][1]]))
    rates = rates.clip(0, 1)
    radius = sqrt(log(2*len(seeds)*(len(rates)+8)/.01)/(2*shots))
    samples = np.stack([rng.binomial(shots, rates) for rng in rngs])
    assert np.max(abs(samples/shots - rates)) <= radius
    assert np.all(samples[:, 4]/shots > 2*radius)
    assert np.all(samples[:, 2]/shots > 2*radius)
    return clean({"booking": record, "archived_generator_phase_radians": eigenphase,
                  "supplied_fractional_angle_radians": angle,
                  "calibration": reference, "launches": READER_TAGS,
                  "posted_negative_count_controls": list(range(len(panels))),
                  "common_comparison_at_each_posting_count": selected,
                  "supplied_weak_algebra": weak,
                  "recorded_parity_by_sign": recorded, "fractional_reversal": echo,
                  "simulated_banks": {
                      "starts_per_offer": shots, "seeds": seeds,
                      "rate_order": ["ordinary_dark", "supplied_dark", *echo,
                                     "right_load_with_plus_parity_from_left",
                                     "right_load_with_minus_parity_from_right"],
                      "rates": rates, "counts_by_bank": samples.tolist(),
                      "simultaneous_99_probability_margin": radius,
                      "local_charge_meter": charge_samples(
                          rngs, shots, reference,
                          np.array(selected["right_load_by_launch_before_posted_and_half_turn"])[[0, 2]].T,
                          radius)}})


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    result = run()
    if args.write:
        RECEIPT.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
    else:
        verify(json.loads(RECEIPT.read_bytes()), result)
    print(result["booking"], result["fractional_reversal"],
          result["simulated_banks"]["local_charge_meter"]["signed_steps_by_bank"])
