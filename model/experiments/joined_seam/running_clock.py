"""Exact terminal records for a neutral hand carried by a full-stock swap."""

import argparse
from itertools import product
import json
from pathlib import Path

import sympy as sp

from model.experiments.joined_seam.current_epoch import gateway_clock_transfer, oriented_cell_frames
from model.experiments.joined_seam.replay import KAPPA, LOADS, charged_write


RECORDS = Path(__file__).with_name("running_clock_records.json")
GATEWAY = (0, 12)


def lifted_write(left, right):
    stock_a, hand_a = left
    stock_b, hand_b = right
    return {
        (coin, d, (a, hand_a), (b, hand_b)): weight
        for (coin, d, a, b), weight in charged_write(stock_a, stock_b).items()
    }


def reverse_written(word):
    coin, d, (a, h), (b, k) = word
    stocks = (b, a) if d == 0 else (a, b)
    return coin, -d, (stocks[0], k), (stocks[1], h)


def certify_lift():
    port_words = list(product(range(len(LOADS)), range(2)))
    seen = set()
    for left, right in product(port_words, repeat=2):
        write = lifted_write(left, right)
        assert sum(weight**2 for weight in write.values()) == 1
        assert seen.isdisjoint(write)
        seen.update(write)
        assert {reverse_written(w): k for w, k in write.items()} == lifted_write(right, left)
        difference = LOADS[left[0]] - LOADS[right[0]]
        assert all(d**2 == difference**2 for _, d, _, _ in write)
        assert KAPPA * difference**2 % 2 == 0

    # The local on-site hand pair and the hand swap commute on the full hand space.
    generator = sp.Matrix([[0, -sp.I], [sp.I, 0]])
    onsite = sp.kronecker_product(generator, sp.eye(2)) + sp.kronecker_product(sp.eye(2), generator)
    hand_swap = sp.eye(4)
    hand_swap.row_swap(1, 2)
    assert hand_swap * onsite == onsite * hand_swap
    return {"levels_per_port": len(port_words), "blank_input_columns": len(port_words)**2,
            "distinct_written_indices": len(seen)}


def material_rate():
    frame, _ = oriented_cell_frames()
    a, b = frame[:, 0], frame[:, 1]
    axis = (a+b)/4 + a.cross(b)/8
    gamma_squared_over_pi_squared = sp.expand(axis.dot(axis) / 25)
    golden = (1 + sp.sqrt(5)) / 2
    rate = golden * sp.sqrt(5) / 20
    assert sp.expand(rate**2) == gamma_squared_over_pi_squared
    return sp.expand(rate)


def collect(location_probability, cos_phase, sin_phase, fidelity):
    """Both complete hand settings with location and Bell records retained."""
    joint = {}
    for setting, expectation in (("Z", cos_phase), ("X", sin_phase)):
        joint[setting] = []
        for receiver, clock_sign, code_match in product(location_probability, (1, -1), (True, False)):
            clock = (1 + clock_sign * expectation)/2
            code = fidelity if code_match else 1 - fidelity
            weight = sp.expand(location_probability[receiver] * clock * code)
            joint[setting].append({"observer": receiver, "hand_sign": clock_sign,
                                   "reference_match": code_match, "probability": str(weight)})
        assert sp.expand(sum(sp.sympify(x["probability"]) for x in joint[setting])) == 1
    return joint


def gateway_records(rate):
    half = sp.Rational(1, 2)
    parameters = {
        # Duration in pi units, arrival weight, clock armed during the dwell.
        "half_crossing": (half, half, True),
        "one_running_crossing": (1, 1, True),
        "one_parked_crossing": (1, 1, False),
        "one_stationary_wait": (1, 0, True),
        "routed_running_word": (84, 1, True),
        "routed_parked_word": (84, 1, False),
    }
    traced_turn = (3 - 2)**2 * sp.Rational(1, 25)
    replaced = sp.Rational(1, 25)
    rows = {}
    for name, (duration, arrival, armed) in parameters.items():
        phase = sp.expand(2 * rate * sp.pi * duration) if armed else sp.S.Zero
        location = {"launch": 1 - arrival, "arrival": arrival}
        x, z = sp.sin(phase), sp.cos(phase)
        rows[name] = {"exposure_in_pi_units": str(duration), "arrival_probability": str(arrival),
                      "relative_hand_phase": str(phase), "records": collect(location, z, x, sp.S.One)}

    subject = rows["one_running_crossing"]
    phase = sp.sympify(subject["relative_hand_phase"])
    location = {"launch": 0, "arrival": 1}
    for name, fidelity in (("central_turn_original_analyzer", traced_turn),
                           ("central_turn_matched_analyzer", sp.S.One),
                           ("replacement_matched_analyzer", replaced)):
        rows[name] = {"exposure_in_pi_units": "1", "arrival_probability": "1",
                      "relative_hand_phase": str(phase),
                      "records": collect(location, sp.cos(phase), sp.sin(phase), fidelity)}
    assert 0 < phase < sp.pi
    return rows


def matched_exposure_records(rate):
    half = sp.Rational(1, 2)
    reverse = 3 * half
    idle = [half] * 5 + [reverse] * 5
    changed_signs = [reverse, *idle[1:5], half, *idle[6:]]
    assert len(idle) == len(changed_signs) == 10
    assert sum(idle) == sum(changed_signs) == 10

    phase = sp.expand(20 * rate * sp.pi)
    return {
        "fixed_elapsed_exposure_in_pi_units": "10",
        "idle_bank_durations_in_pi_units": [str(x) for x in idle],
        "changed_sign_bank_durations_in_pi_units": [str(x) for x in changed_signs],
        "hand_phase_for_both_banks": str(phase),
        "joint_readers_see_same_hand": {
            name: [str((1 + mean)/2), str((1 - mean)/2)]
            for name, mean in (("Z", sp.cos(phase)), ("X", sp.sin(phase)))
        },
    }


def synchronized_hands_control():
    zero, one = sp.eye(2)[:, 0], sp.eye(2)[:, 1]
    hand_swap = sp.eye(4)
    hand_swap.row_swap(1, 2)
    full_swap = sp.kronecker_product(sp.Matrix([[0, 1], [1, 0]]), hand_swap)
    contact = (sp.eye(8) + sp.I * full_swap) / sp.sqrt(2)
    plus_order = (zero + sp.I * one) / sp.sqrt(2)
    effect = sp.kronecker_product(plus_order * plus_order.H, sp.eye(4))
    arms = {"same_hand": zero, "half_overlap": (zero + one) / sp.sqrt(2), "orthogonal_hand": one}
    records = {}
    for label, second_hand in arms.items():
        arrival = contact * sp.kronecker_product(zero, zero, second_hand)
        plus = (arrival.H * effect * arrival)[0]
        records[label] = [str(plus), str(1 - plus)]
    assert [p[0] for p in records.values()] == ["1", "3/4", "1/2"]
    return records


def run():
    rate = material_rate()
    word = gateway_clock_transfer()
    assert word["gateway"] == list(GATEWAY) and word["whole_stock_exchange_durations_in_pi_units"] == 84
    return {"clock_lift": certify_lift(), "onsite_hand_rate_in_exchange_units": str(rate),
            "donor": "Q_p=0 Mamenas-Visser first triplet, internal seam (0,1), fixed contrast s=1",
            "gateway": list(GATEWAY), "exact_comparisons": gateway_records(rate),
            "matched_ten_contact_comparison": matched_exposure_records(rate),
            "partial_swap_readout_with_hand_overlap_controls": synchronized_hands_control()}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    options = parser.add_mutually_exclusive_group()
    options.add_argument("--check", action="store_true")
    options.add_argument("--write", action="store_true")
    args = parser.parse_args()
    result = json.dumps(run(), indent=2) + "\n"
    if args.check:
        if RECORDS.read_text() != result:
            raise SystemExit("Running-clock records differ.")
        print("Exact running-clock records match.")
    elif args.write:
        RECORDS.write_text(result)
    else:
        print(result, end="")


if __name__ == "__main__":
    main()
