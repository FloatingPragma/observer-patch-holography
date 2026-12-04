"""Two signed source switches and a complete forward material comparison."""

import argparse
from collections import Counter
from fractions import Fraction
from hashlib import sha256
from itertools import product
import json
from pathlib import Path

import sympy as sp

from model.experiments.joined_seam.replay import DOUBLE, LOADS, VACANT, WEAK_DOWN, WEAK_UP
from ...electric import CHARGE_THIRDS, ElectricField, repair_terms, swap_term
from ...particles.colour_binding import KAPPA
from ..receipts import matches
from ..row_04.released_phase import WIRING, WIRING_SHA256


HERE = Path(__file__).resolve().parent
LABELS = range(len(LOADS))
REFERENCE = (WEAK_UP, WEAK_DOWN)
HOLES = {VACANT: DOUBLE, DOUBLE: VACANT, WEAK_UP: WEAK_DOWN, WEAK_DOWN: WEAK_UP}


def require(condition, message):
    if not condition:
        raise ValueError(message)


def local_charge(stock, reference):
    return CHARGE_THIRDS[stock] - CHARGE_THIRDS[reference]


def swapped_word(word):
    left, right, flux, collar = word
    term = swap_term(left, right, flux)
    require(term.amplitude == 1, "The booked exchange changes the phase")
    return term.left, term.right, term.flux, collar


def energy_readout(state):
    """Exact mean of the squared load contrast and the dressed odd-exchange projector."""
    norm = sum(amplitude**2 for amplitude in state.values())
    contrast = sum(amplitude**2 * (LOADS[left] - LOADS[right])**2
                   for (left, right, _, _), amplitude in state.items()) / norm
    overlap = sum(amplitude * state.get(swapped_word(word), 0)
                  for word, amplitude in state.items()) / norm
    odd = (1 - overlap) / 2
    return {"squared_contrast": str(contrast), "odd_probability": str(odd),
            "mean": str(KAPPA * contrast + odd)}


def compare(source, reference=REFERENCE, *, incoming=0, enrolled=True):
    """The two endpoint observers share sharp charge and load on the same book."""
    left, right = source
    before = {(left, right, incoming, None): Fraction(1)}
    if enrolled:
        after = {(t.left, t.right, t.flux, t.collar): Fraction(t.amplitude)
                 for t in repair_terms(left, right, incoming)}
    else:
        after = before
    require(sum(a*a for a in after.values()) == 1, "Incomplete material comparison")
    excess = [local_charge(x, r) for x, r in zip(source, reference, strict=True)]
    rows = []
    clear = Fraction(0)
    load_match = Fraction(0)
    for (a, b, flux, collar), amplitude in sorted(after.items()):
        changes = [local_charge(x, r) for x, r in zip((a, b), reference, strict=True)]
        current = flux - incoming
        require([changes[0] - excess[0], changes[1] - excess[1]] == [current, -current],
                "The copied current disagrees with the endpoint changes")
        restored = (a, b) == reference
        probability = amplitude**2
        if restored:
            clear += probability
        if (LOADS[a], LOADS[b]) == tuple(LOADS[r] for r in reference):
            load_match += probability
        rows.append({"output": [a, b], "relative_charge_thirds": changes,
                     "current_thirds_into_left": current, "collar": list(collar) if collar else None,
                     "amplitude": str(amplitude), "probability": str(probability)})
    return {
        "input": list(source), "reference": list(reference), "enrolled": enrolled,
        "input_excess_thirds": excess, "histories": rows,
        "restored_reference_probability": str(clear), "both_loads_match_probability": str(load_match),
        "input_meter": energy_readout(before), "output_meter_before_resolving_charges": energy_readout(after),
    }


def classify():
    """Every sharp input, with every sharp two-port reference chosen before service."""
    words = list(product(LABELS, repeat=2))
    restorations = set()
    for source in words:
        for term in repair_terms(*source):
            target = term.left, term.right
            excess = tuple(local_charge(x, r) for x, r in zip(source, target, strict=True))
            if set(excess) == {-3, 3}:
                restorations.add((source, target))
    # Every sharp branch with nonzero amplitude whose output equals the complete
    # reference appears above. The other references give zero for that event.
    return {"sharp_input_reference_pairs": len(words)**2,
            "opposite_unit_sources_with_nonzero_restoration": [
                {"input": list(s), "reference": list(r),
                 "probability": compare(s, r)["restored_reference_probability"]}
                for s, r in sorted(restorations)]}


def hole_word(word):
    """Conjugate the oriented stocks, flux and collar. Return the collar phase separately."""
    left, right, flux, collar = word
    phase = 1
    if collar is not None:
        coin, contrast = collar
        collar = (coin, -contrast)
        phase = -1
    return (HOLES[left], HOLES[right], -flux, collar), phase


def signed_column(terms):
    return {(t.left, t.right, t.flux, t.collar): Fraction(t.amplitude) for t in terms}


def weak_conjugacy():
    """Intertwine complete signed columns, also for a source entangled with another register."""
    flux = sp.Symbol("f", real=True)
    for stock, hole in HOLES.items():
        require(HOLES[hole] == stock and LOADS[hole] == 2 - LOADS[stock]
                and CHARGE_THIRDS[hole] == -3 - CHARGE_THIRDS[stock], "Wrong weak particle-hole map")
    for left, right in product(HOLES, repeat=2):
        for operation in (repair_terms, lambda a, b, f: (swap_term(a, b, f),)):
            expected = signed_column(operation(HOLES[left], HOLES[right], -flux))
            expected_mirror = signed_column(operation(HOLES[right], HOLES[left], flux))
            actual = {}
            mirrored = {}
            for word, amplitude in signed_column(operation(left, right, flux)).items():
                transformed, phase = hole_word(word)
                recovered, second_phase = hole_word(transformed)
                require(recovered == word and phase * second_phase == 1, "Conjugacy is not involutive")
                actual[transformed] = phase * amplitude
                a, b, outgoing, collar = word
                mirrored[HOLES[b], HOLES[a], outgoing, collar] = amplitude
            require(actual == expected, "Weak conjugacy fails on a complete electric column")
            require(mirrored == expected_mirror, "Mirrored conjugacy fails on the contact")
    # Equal coherent sum of a strict and a quiet input with identical local
    # charges. The equal weighting is normalized in the interference readout.
    coherent = {}
    unsigned = {}
    for left, right in ((DOUBLE, VACANT), (WEAK_DOWN, WEAK_UP)):
        coherent.update(signed_column(repair_terms(HOLES[left], HOLES[right], 0)))
        for word, amplitude in signed_column(repair_terms(left, right, 0)).items():
            transformed, _ = hole_word(word)
            unsigned[transformed] = amplitude
    require(set(coherent) == set(unsigned), "Different readouts in the collar-phase control")
    norm = sum(a**2 for a in coherent.values())
    overlap = sum(a * unsigned[word] for word, a in coherent.items()) / norm

    # A nonzero circulation and a finite time step exercise both signs of the
    # face kick and seam kick. The same linear update applies on any face matrix.
    triangle = ((0, 1), (1, 2), (0, 2))
    face = (0, 1, 2)
    field, reflected = (ElectricField(triangle, {(0, 1): q}, faces=[face]) for q in (1, -1))
    for _ in range(3):
        field.step()
        reflected.step()
        require(all(field.read(*edge) == -reflected.read(*edge) for edge in triangle)
                and field._magnetic[face] == -reflected._magnetic[face], "Field step changes conjugacy")

    charges = Counter(CHARGE_THIRDS)
    centre_sum = min(charges) + max(charges)
    missing = sorted({centre_sum - charge for charge in charges} - set(charges))
    require(missing and -3 - CHARGE_THIRDS[1] not in charges, "Unexpected seven-stock reflection")
    def mirror(pair):
        return HOLES[pair[1]], HOLES[pair[0]]

    negative, positive = (DOUBLE, WEAK_DOWN), (WEAK_UP, VACANT)
    require(mirror(REFERENCE) == REFERENCE and mirror((DOUBLE, VACANT)) == (DOUBLE, VACANT)
            and mirror(negative) == positive,
            "The reflected conjugates have different source references")
    return {"weak_conjugate_stock": [HOLES.get(s) for s in LABELS],
            "charge_reflection_sum_thirds": -3, "load_reflection_sum": 2,
            "primary_columns": len(HOLES)**2, "booked_columns": len(HOLES)**2,
            "strict_collar_phase": -1, "blank_collar_phase": 1,
            "strict_quiet_coherent_overlap_without_collar_phase_squared": str(overlap**2),
            "single_switches_conjugate_on_reflected_contact": True,
            "three_tick_field_reversal_check": True,
            "seven_stock_charge_reflection_extrema_sum": centre_sum,
            "missing_reflected_seven_stock_charges_thirds": missing}


def continuation(source, reference):
    """Compare unobserved contact evolution with one recorded feedback decision."""
    terms = repair_terms(*source)
    wave = {(t.left, t.right, t.flux, t.collar): Fraction(t.amplitude) for t in terms}
    for word, amplitude in wave.items():
        require(wave.get(swapped_word(word), 0) == -amplitude, "Lost dressed exchange parity")
        left, right, flux, _ = word
        quiet, = repair_terms(left, right, flux)
        require((quiet.left, quiet.right, quiet.flux, quiet.collar, quiet.amplitude)
                == (left, right, flux, None, 1), "Subsequent ordinary service moves the products")

    branches = Counter()
    outcomes = set()
    for word, amplitude in wave.items():
        left, right, _, _ = word
        book = (left, right) != reference
        a, b, current, _ = swapped_word(word) if book else word
        outcomes.add((a, b, current))
        require((a, b) == reference, "Conditional booking failed to restore the reference")
        branches[int(book)] += amplitude**2
    require(len(outcomes) == 1, "Terminal current distinguishes the feedback paths")
    a, b, current = outcomes.pop()
    # V is the full signed strict write. Returning to the original input under
    # an ideal inverse tests the projector V|source><source|V*. An unread copy
    # of a record removes the cross terms between its different values.
    inverse = {}
    for readout, record in (
        ("no_read", lambda word: ()),
        ("charge_copy", lambda word: word[:2]),
        ("collar_coin_copy", lambda word: word[3][0]),
        ("charge_and_coin_copies", lambda word: (word[:2], word[3][0])),
    ):
        blocks = Counter()
        for word, amplitude in wave.items():
            blocks[record(word)] += amplitude**2
        inverse[readout] = str(sum(p*p for p in blocks.values()))
    return {"coherent_output_exchange_eigenvalue": -1,
            "fixed_exchange_exposure_reference_probability": str(branches[0]),
            "feedback_probability_no_booking": str(branches[0]),
            "feedback_probability_one_booking": str(branches[1]),
            "feedback_terminal_stocks": [a, b], "feedback_terminal_current_thirds": current,
            "feedback_terminal_meter": energy_readout({(a, b, current, None): Fraction(1)}),
            "ideal_full_inverse_input_return_probability": inverse}


def vacancy_control():
    """Check all columns used by the colour-determinant and lower-stock source."""
    counts = [0, 0]
    strict_losses = 0
    for left, right in product(LABELS, repeat=2):
        stored_load = LOADS[left] + LOADS[right]
        colours = [int(left == c) + int(right == c) for c in (1, 2, 3)]
        for terms, index in ((repair_terms(left, right), 0), ((swap_term(left, right),), 1)):
            for term in terms:
                require(LOADS[term.left] + LOADS[term.right] == stored_load,
                        "A comparison fails total load conservation")
                require([int(term.left == c) + int(term.right == c) for c in (1, 2, 3)] == colours,
                        "A comparison changes a colour population")
                lost = (left, right).count(DOUBLE) - (term.left, term.right).count(DOUBLE)
                require(lost == int(index == 0 and {left, right} == {VACANT, DOUBLE}),
                        "Unexpected change in the number of double loads")
                strict_losses += lost
                counts[index] += 1
    stocks = (1, 2, 3, WEAK_UP, WEAK_DOWN)
    return {"primary_terms_checked": counts[0], "full_swap_terms_checked": counts[1],
            "strict_terms_consuming_one_double": strict_losses,
            "joint_charge_thirds": sum(CHARGE_THIRDS[x] for x in stocks),
            "total_load": sum(LOADS[x] for x in stocks), "colour_populations": [1, 1, 1],
            "whole_vacancy_probability_after_native_operations": "0"}


def report():
    raw = WIRING.read_bytes()
    require(sha256(raw).hexdigest() == WIRING_SHA256, "Different Level 202 camera")
    wiring = json.loads(raw)
    birth = wiring["source"]
    require(birth["strict"] and [v & 3 for v in birth["receipts"]] == [0, 2],
            "The named contact needs the archived vacancy and double")
    # Put the double first in both the local meter and its signed orientation.
    source = (DOUBLE, VACANT)
    arms = {"reference": compare(REFERENCE), "negative_only": compare((DOUBLE, WEAK_DOWN)),
            "positive_only": compare((WEAK_UP, VACANT)), "pair": compare(source),
            "pair_abstention": compare(source, enrolled=False)}
    means = {k: Fraction(v["input_meter"]["mean"]) for k, v in arms.items()}
    return {
        "run": wiring["run"], "manifest_sha256": wiring["manifestSHA256"],
        "wiring_sha256": WIRING_SHA256, "rank": birth["rank"],
        "double_then_vacancy_offsets": [birth["b"], birth["a"]],
        "archived_inward_current_into_double_thirds": -birth["outward"],
        "arms": arms,
        "pair_input_energy_minus_two_singles_plus_reference": str(
            means["pair"] - means["negative_only"] - means["positive_only"] + means["reference"]),
        "conjugacy_on_the_weak_stock_sector": weak_conjugacy(),
        "all_sharp_references": classify(), "continuation_at_parked_field_clock": continuation(source, REFERENCE),
        "absolute_colour_singlet_and_lower_on_vacancy": vacancy_control(),
    }


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--verify", action="store_true")
    args = cli.parse_args()
    result = report()
    if args.verify:
        require(matches(HERE / "native-channel.json", result), "Different native channel readings")
        print("Verified both charge switches, every strict restoration and the feedback control.")
    else:
        print(json.dumps(result, indent=2))
