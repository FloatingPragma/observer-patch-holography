"""Compare reciprocal custody and winding with an independent-colour control."""

from collections import Counter
from fractions import Fraction
from hashlib import sha256
from itertools import product
import json

from model.experiments.joined_seam.replay import DOUBLE, VACANT, WEAK_DOWN, WEAK_UP, charged_write

from ...electric import CHARGE_THIRDS, LinkTerm, repair_terms, swap_term
from .archived_gate_comparison import ARCHIVE, EXPECTED_MANIFEST, HERE, RUN, check


def term_with_abelian_shift(left, right, prior, x, y, amplitude=1, collar=None):
    current = CHARGE_THIRDS[x] - CHARGE_THIRDS[left]
    check(current == CHARGE_THIRDS[right] - CHARGE_THIRDS[y], "Unbalanced charge shift")
    return LinkTerm(x, y, prior + current, amplitude, collar, prior)


def compare_native_terms():
    colours = set(range(1, WEAK_UP))
    rows = 0
    stock_labels = range(len(CHARGE_THIRDS))
    for left, right, prior in product(stock_labels, stock_labels, map(Fraction, ("0", "1/9", "-8/9"))):
        if {left, right} == {VACANT, DOUBLE}:
            material = charged_write(left, right)
            expected_repair = tuple(
                term_with_abelian_shift(left, right, prior, x, y, amplitude, (coin, contrast))
                for (coin, contrast, x, y), amplitude in material.items()
            )
        else:
            expected_repair = (term_with_abelian_shift(left, right, prior, left, right),)
        expected_swap = term_with_abelian_shift(left, right, prior, right, left)
        check(repair_terms(left, right, prior) == expected_repair, "Primary repair differs from factorized control")
        check(swap_term(left, right, prior) == expected_swap, "Booked swap differs from factorized control")

        for term in (*expected_repair, expected_swap):
            left_triplet = int(term.left in colours) - int(left in colours)
            right_triplet = int(term.right in colours) - int(right in colours)
            unit_change = int(term.left in (WEAK_DOWN, DOUBLE)) - int(left in (WEAK_DOWN, DOUBLE))
            check(left_triplet == -right_triplet, "Custody change is not reciprocal")
            check(term.flux - prior == left_triplet - 3 * unit_change, "Invalid custody and flux relation")
        rows += 1
    return rows


def compare_receipts():
    manifest = (ARCHIVE / RUN / "manifest.json").read_bytes()
    check(sha256(manifest).hexdigest() == EXPECTED_MANIFEST, "Native manifest changed")
    cut_path = HERE / "neutral-reference-cuts.json"
    cut_bytes = cut_path.read_bytes()
    cuts = json.loads(cut_bytes)
    same_copy = json.loads((HERE / "winding-colour-readout.json").read_bytes())
    bookings = json.loads((HERE / "archived-gate-comparison.json").read_bytes())
    reservations = json.loads((HERE / "observer-reservations.json").read_bytes())
    check(all(receipt["native_manifest_sha256"] == EXPECTED_MANIFEST
              for receipt in (cuts, same_copy, bookings, reservations)),
          "Incompatible run receipts")
    check(sha256(cut_bytes).hexdigest() == same_copy["perimeter_receipt_sha256"], "Perimeter receipt changed")

    granted = {(offer["source"], offer["receiver"], offer["slot"], offer["return_slot"])
               for offer in reservations["offers"] if offer["disposition"] == 1}
    classes = Counter()
    for booking in bookings["cases"]:
        key = (booking["source"], booking["receiver"], booking["source_slot"], booking["receiver_slot"])
        granted.remove(key)
        own, peer = booking["source_charge_thirds"], booking["receiver_charge_thirds"]
        check({own, peer} <= {0, 1, -3}, "Booking does not carry two retained singles")
        triplet_current = int(peer == 1) - int(own == 1)
        check(booking["read_forward_thirds"] == [peer - own, own - peer], "Missing signed current")
        check(booking["read_return_thirds"] == [0, 0], "Inverse fails to restore current")
        check((peer - own) % 3 == triplet_current % 3, "Wrong triplet class")
        classes[triplet_current % 3] += 1
    check(not granted, "Receipt missing for an admitted booking")

    for case in cuts["cases"]:
        cut = case["enlarged_cut"] or case["one_home_cut"]
        receiver, donor = case["neutral_home"], case["one_third_donor"]
        check(receiver in cut["owners"] and donor not in cut["owners"], "Perimeter does not separate the booking")
        check(not cut["unread_crossings"] and not case["spectator_forward_change_thirds"], "Unresolved crossing")
        crossings = cut["ordered_crossings"]
        check([edge["dual_faces"][1] for edge in crossings] ==
              [edge["dual_faces"][0] for edge in crossings[1:] + crossings[:1]], "Open perimeter")
        booking_count = 0
        for edge in crossings:
            before, forward, inverse = edge["outward_thirds"]
            check(edge["facing_thirds"] == [-before, -forward, -inverse], "Different facing readings")
            if edge["inner"][0] == receiver and edge["outer"][0] == donor:
                booking_count += 1
                # Archive colour sector here is inferred from the sharp stock calibration.
                check((forward - before, inverse - before) == (1, 0), "Booking current differs")
        totals = [sum(values) for values in zip(*(edge["outward_thirds"] for edge in crossings), strict=True)]
        check(booking_count == 1 and totals == cut["summed_thirds"] == [0, 1, 0], "Wrong closed-cut receipt")

    reports = {}
    for arm, region_current in (("forward", 1), ("withheld", 0), ("inverse", 0)):
        stage = same_copy["stages"][arm]
        record = stage["joint_record"]
        flux = record["outward_thirds_by_ordered_crossing"]
        check(record["facing_thirds_by_ordered_crossing"] == [-value for value in flux], "One-sided receipt")
        check(sum(flux) == region_current, "Independent colour comparison has a different perimeter")
        counts = record["colour_outcomes_by_common_basis"]
        admitted = sum(sum(row) for row in counts)
        check(admitted + record["colour_refusals"] == stage["incoming_heralded"], "Lost detector outcomes")
        check(admitted == region_current * stage["incoming_heralded"], "Colour and flux are not joined")
        reports[arm] = dict(turn=str(Fraction(sum(flux), 3)), colour_admitted=admitted,
                            heralded=stage["incoming_heralded"])
    return dict(manifest=EXPECTED_MANIFEST, forward_classes=dict(sorted(classes.items())),
                agreed_archive_cuts=len(cuts["cases"]), joint_comparisons=reports)


if __name__ == "__main__":
    result = compare_receipts()
    result["factorized_control_inputs"] = compare_native_terms()
    print(json.dumps(result, indent=2))
