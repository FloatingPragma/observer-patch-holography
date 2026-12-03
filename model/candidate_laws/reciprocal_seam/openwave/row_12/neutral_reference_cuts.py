"""Read original sharp perimeters around every booked neutral home paired with +e/3."""

import argparse
from fractions import Fraction
import json
from pathlib import Path

import numpy as np

from . import archived_gate_comparison as companion
from .blind_winding import Chart
from .natural_rim_cuts import sha


HERE = Path(__file__).resolve().parent
OUTPUT = HERE / "neutral-reference-cuts.json"
MISSING = -128
check = companion.check


def pointers(electric, row, slot):
    primary = int(electric[row, slot])
    if int(electric[row, 7]) == slot:
        forward, inverse = map(int, electric[row, 3:5])
        check(MISSING not in (primary, forward, inverse), "Booked electrode absent")
        return [primary, forward, inverse]
    # Only a booked seam receives a forward and inverse write in this instrument.
    return [None if primary == MISSING else primary] * 3


def agreed_pointers(electric, row, slot, peer, reverse):
    inside, outside = pointers(electric, row, slot), pointers(electric, peer, reverse)
    check(
        outside == [None if a is None else -a for a in inside],
        "Facing readings disagree",
    )
    return inside, outside


def cut(chart, electric, region):
    boundary = []
    for a, b in chart.cut(region):
        slots = np.flatnonzero(chart.graph[a] == b)
        check(len(slots) == 1, "Boundary observer has an ambiguous facing port")
        s = int(slots[0])
        peer, t = chart.follow(a, s)
        check(peer == b and a in region and b not in region, "Wrong cut orientation")
        inside, outside = agreed_pointers(electric, a, s, b, t)
        first = chart.face(b, t)[0]
        last = chart.face(a, s)[0]
        boundary.append(
            dict(
                inner=[a, s],
                outer=[b, t],
                dual_faces=[first, last],
                outward_thirds=inside,
                facing_thirds=outside,
            )
        )
    # Check the linked face cycle independently of Chart.cut's successor walk.
    starts = [item["dual_faces"][0] for item in boundary]
    ends = [item["dual_faces"][1] for item in boundary]
    check(
        ends == starts[1:] + starts[:1] and len(set(starts)) == len(boundary),
        "Cut is not a simple closed dual cycle",
    )
    unread = sum(item["outward_thirds"][0] is None for item in boundary)
    sums = [
        None if unread else sum(item["outward_thirds"][i] for item in boundary)
        for i in range(3)
    ]
    return dict(
        owners=sorted(region),
        ordered_crossings=boundary,
        unread_crossings=unread,
        summed_thirds=sums,
        turns=[None if x is None else str(Fraction(x, 3)) for x in sums],
    )


def booking_share(chart, electric, row):
    initial, settled, slot = map(int, electric[row, 5:8])
    if slot == MISSING:
        return dict(
            owner=row,
            initial_thirds=initial,
            settled_thirds=settled,
            booked_peer=None,
            predicted_change_thirds=0,
        )
    peer, reverse = chart.follow(row, slot)
    check(int(electric[peer, 7]) == reverse, "Spectator booking not reciprocal")
    return dict(
        owner=row,
        initial_thirds=initial,
        settled_thirds=settled,
        booked_peer=peer,
        predicted_change_thirds=int(electric[peer, 6]) - settled,
    )


def enclosure(chart, electric, home, donor, include_spectator_partners=True):
    # Grow simultaneously across unread links and both ends of a changing spectator swap.
    # The rule uses only availability, booking slots and settled charges, never the field outcome.
    region = {home}
    additions = []
    while True:
        unseen, partners = set(), set()
        for row in region:
            for slot in range(3):
                peer, rev = chart.follow(row, slot)
                missing = int(electric[row, slot]) == MISSING
                check(
                    missing == (int(electric[peer, rev]) == MISSING),
                    "Asymmetric unread seam",
                )
                if missing and peer not in region:
                    unseen.add(peer)
            if include_spectator_partners and row != home:
                stock = booking_share(chart, electric, row)
                if (
                    stock["predicted_change_thirds"]
                    and stock["booked_peer"] not in region
                ):
                    partners.add(stock["booked_peer"])
        if not (unseen or partners):
            return region, additions
        check(
            donor not in (unseen | partners), "Required enlargement encloses the donor"
        )
        additions.append(
            dict(
                across_unread=sorted(unseen),
                changing_spectator_partners=sorted(partners),
            )
        )
        region.update(unseen, partners)


def capture(chart, electric, home, donor):
    one = cut(chart, electric, {home})
    region, additions = enclosure(chart, electric, home, donor)
    chosen = cut(chart, electric, region) if additions else one
    check(chosen["unread_crossings"] == 0, "Chosen perimeter is incomplete")
    stock = booking_share(chart, electric, home)
    other = booking_share(chart, electric, donor)
    check(
        (stock["initial_thirds"], stock["settled_thirds"], stock["booked_peer"])
        == (0, 0, donor)
        and (other["initial_thirds"], other["settled_thirds"], other["booked_peer"])
        == (1, 1, home),
        "Neutral reference or paired one-third donor changed",
    )
    spectators = [
        booking_share(chart, electric, row) for row in sorted(region - {home})
    ]
    for item in spectators:
        peer = item["booked_peer"]
        if peer is None:
            continue
        row = item["owner"]
        s = int(electric[row, 7])
        _, t = chart.follow(row, s)
        inside, _ = agreed_pointers(electric, row, s, peer, t)
        item["read_booked_change_and_return_thirds"] = [
            inside[i] - inside[0] for i in (1, 2)
        ]
        check(
            item["read_booked_change_and_return_thirds"]
            == [item["predicted_change_thirds"], 0],
            "Spectator booked-electrode reading differs from its independent matter prediction",
        )
    spectator_change = sum(s["predicted_change_thirds"] for s in spectators)
    check(spectator_change == 0, "Spectator changes do not cancel")
    initial = sum(s["initial_thirds"] for s in [stock, *spectators])
    settled = sum(s["settled_thirds"] for s in [stock, *spectators])
    primary, forward, inverse = chosen["summed_thirds"]
    check(
        primary == settled - initial and inverse == primary,
        "Reference or inverse mismatch",
    )
    # Gauss change on the agreed cut; subtract the spectators' net change to isolate the home.
    inferred = stock["settled_thirds"] + forward - primary - spectator_change
    accounting_control = None
    if any(step["changing_spectator_partners"] for step in additions):
        mask_region, _ = enclosure(
            chart, electric, home, donor, include_spectator_partners=False
        )
        mask_cut = cut(chart, electric, mask_region)
        check(mask_cut["unread_crossings"] == 0, "Control cut incomplete")
        contrast = mask_cut["summed_thirds"][1] - mask_cut["summed_thirds"][0]
        subset = [s for s in spectators if s["owner"] in mask_region]
        net = sum(s["predicted_change_thirds"] for s in subset)
        check(contrast - net == inferred, "Control cut spectator accounting differs")
        accounting_control = dict(
            cut_enlarged_only_across_unread_seams=mask_cut,
            included_spectators=subset,
            spectator_forward_change_thirds=net,
            home_forward_change_after_spectator_subtraction_thirds=contrast - net,
        )
    return dict(
        neutral_home=home,
        one_third_donor=donor,
        neutral_reference=stock,
        donor_reference=other,
        one_home_cut=one,
        enlargement_steps=additions,
        enlarged_cut=chosen if additions else None,
        spectator_accounting_control=accounting_control,
        spectators=spectators,
        enclosed_initial_and_settled_stock_thirds=[initial, settled],
        spectator_forward_change_thirds=spectator_change,
        inferred_forward_home_charge_thirds=inferred,
    )


def run(archive, ldc, hash_inputs=False):
    original = companion.run(archive, ldc)
    directory = archive / companion.RUN
    manifest = json.loads((directory / "manifest.json").read_bytes())
    chart = Chart(directory, companion.EXPECTED_MANIFEST)
    material = directory / "material"
    native = manifest["files"]
    entry = native[companion.RUN + "/material/electric.i8"]
    check(
        entry["sha256"] == original["original_electric_sha256"],
        "Electric digest mismatch",
    )
    if hash_inputs:
        for name in [*chart.arrays, "rows.u8", "electric.i8"]:
            check(
                sha(material / name)
                == native[companion.RUN + "/material/" + name]["sha256"],
                f"Native content digest differs for {name}",
            )
    electric = np.memmap(
        material / "electric.i8", dtype="i1", mode="r", shape=(manifest["owners"], 8)
    )
    cases = []
    for pair in original["cases"]:
        a, b = pair["source_charge_thirds"], pair["receiver_charge_thirds"]
        if {a, b} == {0, 1}:
            home, donor = (
                (pair["source"], pair["receiver"])
                if a == 0
                else (pair["receiver"], pair["source"])
            )
            cases.append(capture(chart, electric, home, donor))
    return dict(
        schema="oph.ow12.original-neutral-reference-cuts.v1",
        release=original["release"],
        run=original["run"],
        native_manifest_sha256=original["native_manifest_sha256"],
        original_electric_sha256=entry["sha256"],
        original_shot=original["original_shot"],
        cohort_protocol_sha256=original["cohort_protocol_sha256"],
        window_start=original["window_start"],
        window_size=original["window_size"],
        retained_single_bookings=original["retained_single_bookings"],
        neutral_paired_with_one_third=len(cases),
        complete_one_home_perimeters=sum(
            not w["one_home_cut"]["unread_crossings"] for w in cases
        ),
        completed_by_enlargement=sum(w["enlarged_cut"] is not None for w in cases),
        complete_agreed_perimeters=sum(
            (w["enlarged_cut"] or w["one_home_cut"])["unread_crossings"] == 0
            for w in cases
        ),
        inferred_neutral_to_plus_one_third=sum(
            w["inferred_forward_home_charge_thirds"] == 1 for w in cases
        ),
        stages=["primary relative to preparation", "booked forward", "inverse"],
        face_identifier="Canonical native directed (owner row, slot) in the oriented face.",
        meter="The three settings use matched preparations. Both observers supply records at each enrolled crossing. Unbooked seams retain their primary value under the native rule. Null marks an unread crossing.",
        scope="Every original single-stock booking in the registered window with settled charges 0 and +e/3. Neutral-to-+e/3 at the gaining home is inferred from its measured neutral reference, the change in the agreed perimeter sum, spectator accounting and the native Gauss-change identity. The archive supplies no independent post-booking material click. The measured turns are changes relative to the prepared electrodes. The donor begins with supplied stock.",
        cases=cases,
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--archive", type=Path, default=companion.ARCHIVE)
    cli.add_argument(
        "--ldc", type=Path, default=companion.RER.parent / "large-defect-collider"
    )
    cli.add_argument(
        "--hash-inputs",
        action="store_true",
        help="Stream-check the six mapped native arrays.",
    )
    mode = cli.add_mutually_exclusive_group(required=True)
    mode.add_argument("--verify", action="store_true")
    mode.add_argument("--write", action="store_true")
    args = cli.parse_args()
    result = run(args.archive, args.ldc, args.hash_inputs)
    content = json.dumps(result, indent=2) + "\n"
    if args.verify:
        check(OUTPUT.read_text() == content, "Neutral-reference receipt changed")
    else:
        OUTPUT.write_text(content)
    print(
        f'{result["complete_one_home_perimeters"]} one-home and {result["completed_by_enlargement"]} enlarged; '
        f'{result["inferred_neutral_to_plus_one_third"]}/{result["neutral_paired_with_one_third"]} neutral-to-+e/3'
    )
