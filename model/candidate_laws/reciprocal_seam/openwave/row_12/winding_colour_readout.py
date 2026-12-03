"""On the same replica, compare the winding and the colours of the delivered and stationary stocks."""

import argparse
from hashlib import sha256
from itertools import product
import json
from pathlib import Path

import numpy as np

from ...electric import CHARGE_THIRDS, repair_terms, swap_term
from .archived_gate_comparison import ARCHIVE, EXPECTED_MANIFEST, HERE, RUN, check
from .transported_colour_control import compiled_instruments
from .unselected_colour_exchange import rng_for, probability_interval


CUSTODY = "b42ef7bd8901e8071e492b14ded1b9f00659f05d93d841deabbb00cf3525ca02"
OUTPUT = HERE / "winding-colour-readout.json"
PROTOCOL = dict(
    source="First qualifying neutral-home passage in the original custody census, then the smallest native offset among the eligible stationary neighbours. Incoming stocks in the replica retain three independent five-level references.",
    enrollment="Record all three sharp incoming charges without resolving their colour. Herald home neutral, donor and stationary stock both +e/3. Retain the rejected-charge classes.",
    coincidence="Each final comparison uses a fresh copy. On a single forward copy the observers compare every home perimeter crossing with its facing copy, then compare the delivered and stationary colours in one common compiled basis. Charge, winding and the two local colour results share the same trial. The two colour readouts terminate that copy.",
    controls="Use fresh copies for withholding, full forward and inverse, and an inverse read at the actual donor. Run symmetric and antisymmetric colour-sector controls at the original delivery geometry.",
    shots_per_arm=65536,
    seed=2026120389,
    family_error=0.01,
    family_size=12,
)


def selected_geometry(archive):
    manifest = (archive / RUN / "manifest.json").read_bytes()
    check(sha256(manifest).hexdigest() == EXPECTED_MANIFEST, "Native manifest changed")
    raw = (HERE / "winding-colour-custody.json").read_bytes()
    check(sha256(raw).hexdigest() == CUSTODY, "Native custody census changed")
    custody = json.loads(raw)
    cut_bytes = (HERE / "neutral-reference-cuts.json").read_bytes()
    check(
        sha256(cut_bytes).hexdigest() == custody["neutral_cut_receipt_sha256"],
        "Reference cut changed",
    )
    w = min(
        (c for c in custody["cases"] if c["passing_adjacent_owners"]),
        key=lambda c: (c["home_key_offset"], c["donor_key_offset"]),
    )
    third = min(
        (n for n in w["neighbours"] if n["passed"]), key=lambda n: n["key_offset"]
    )
    cut = next(
        c["one_home_cut"]
        for c in json.loads(cut_bytes)["cases"]
        if c["neutral_home"] == w["home"]
    )
    check(
        cut["owners"] == [w["home"]] and cut["unread_crossings"] == 0,
        "First home has incomplete perimeter",
    )
    outward = [r["outward_thirds"] for r in cut["ordered_crossings"]]
    facing = [r["facing_thirds"] for r in cut["ordered_crossings"]]
    check(np.array_equal(-np.array(outward), facing), "Archive facing copies disagree")
    return custody, w, third, cut


def prepare_paths():
    """Transport the full five-level preparation, including each calibrated link reading."""
    table = {}
    for h, d, s in product(range(1, 6), repeat=3):
        (quiet,) = repair_terms(h, d)
        (beside,) = repair_terms(h, s)
        check(
            (quiet.left, quiet.right, quiet.flux, quiet.amplitude) == (h, d, 0, 1)
            and (beside.left, beside.right, beside.flux, beside.amplitude)
            == (h, s, 0, 1),
            "Ordinary primary changed a retained single",
        )
        sent = swap_term(quiet.left, quiet.right, quiet.flux)
        undo = swap_term(sent.left, sent.right, sent.flux)
        (peer_quiet,) = repair_terms(d, h)
        peer_sent = swap_term(peer_quiet.left, peer_quiet.right, peer_quiet.flux)
        peer_undo = swap_term(peer_sent.left, peer_sent.right, peer_sent.flux)
        check(
            (peer_sent.left, peer_sent.right, peer_sent.flux)
            == (sent.right, sent.left, -sent.flux)
            and (peer_undo.left, peer_undo.right, peer_undo.flux)
            == (undo.right, undo.left, -undo.flux),
            "Order-reversed native material and electric copies disagree",
        )
        check(
            (sent.left, sent.right, sent.flux, sent.amplitude)
            == (d, h, CHARGE_THIRDS[d] - CHARGE_THIRDS[h], 1)
            and (undo.left, undo.right, undo.flux, undo.amplitude) == (h, d, 0, 1),
            "Native exchange or inverse differs",
        )
        table[h, d, s] = {
            "forward": (sent.left, sent.right, s, sent.flux, peer_sent.flux),
            "withheld": (h, d, s, quiet.flux, peer_quiet.flux),
            "inverse": (undo.left, undo.right, s, undo.flux, peer_undo.flux),
        }
    return table


def acquire(stage, source, where, w, cut, table, inst, eps):
    n = PROTOCOL["shots_per_arm"]
    rng = rng_for(
        f"winding-colour/{w['home']}/{stage}/{where}/{source}", PROTOCOL["seed"]
    )
    if source == "independent":
        labels = rng.integers(1, 6, size=(n, 3))
    else:
        # On each coherent calibration the RG and GR paths give the very same charge,
        # field record and orientation. These labels specify their common herald.
        labels = np.tile([4, 1, 2], (n, 1))
        rg, gr = table[4, 1, 2][stage], table[4, 2, 1][stage]
        check(
            rg == (1, 4, 2, 1, -1) and gr == (2, 4, 1, 1, -1),
            "Sector control lost a contributor",
        )
    incoming = np.array(CHARGE_THIRDS)[labels]
    kinds, counts = np.unique(incoming, axis=0, return_counts=True)
    incoming_hist = [
        {"home_donor_neighbour_thirds": entry.tolist(), "shots": int(count)}
        for entry, count in zip(kinds, counts, strict=True)
    ]
    keep = (incoming == [0, 1, 1]).all(axis=1)
    kept_labels = labels[keep]
    history = np.array([table[tuple(word)][stage] for word in kept_labels])
    x = history[:, 0 if where == "home" else 1]
    y = history[:, 2]
    post = (np.array(CHARGE_THIRDS)[x] == 1) & (np.array(CHARGE_THIRDS)[y] == 1)
    gate = next(
        i for i, r in enumerate(cut["ordered_crossings"]) if r["outer"][0] == w["donor"]
    )
    flux = history[:, 3]
    check(len(set(flux)) == 1, "Different link readings within charge herald")
    outward = [0] * len(cut["ordered_crossings"])
    outward[gate] = int(flux[0])
    reciprocal = [0] * len(cut["ordered_crossings"])
    reciprocal[gate] = int(history[0, 4])
    check(np.array_equal(history[:, 4], -flux), "Fresh reciprocal readouts disagree")
    check(
        sum(outward) == CHARGE_THIRDS[history[0, 0]]
        and sum(reciprocal) == -sum(outward),
        "Home charge, reference and perimeter disagree",
    )
    # Emit one histogram of the joint records. Its basis/colour coincidences are
    # counted from precisely the copies contributing this reciprocal perimeter.
    basis = rng.integers(0, 4, size=int(post.sum()))
    if len(basis):
        indexes = (
            3 * (x[post] - 1) + y[post] - 1
            if source == "independent"
            else np.zeros(len(basis), dtype=int)
        )
        cdf = np.cumsum(inst[source][2], axis=-1)
        cdf[:, :, -1] = 1
        local = (rng.random(len(basis))[:, None] >= cdf[basis, indexes]).sum(axis=1)
        bins = np.bincount(9 * basis + local, minlength=36).reshape(4, 9)
    else:
        bins = np.zeros((4, 9), dtype=int)
    clicks = int(bins[:, [0, 4, 8]].sum())
    heralded = int(keep.sum())
    admitted = int(bins.sum())
    check(admitted == int(post.sum()), "Lost a same-copy outcome")
    joint = dict(
        outward_thirds_by_ordered_crossing=outward,
        facing_thirds_by_ordered_crossing=reciprocal,
        colour_refusals=heralded - admitted,
        colour_outcomes_by_common_basis=bins.tolist(),
    )
    out = dict(
        offered=n,
        incoming_charge_histogram=incoming_hist,
        incoming_heralded=heralded,
        incoming_refused=n - heralded,
        joint_record=joint,
        colour_admitted=admitted,
        equal_clicks=clicks,
        incoming_admission_99=probability_interval(
            heralded, n, PROTOCOL["family_size"], PROTOCOL["family_error"]
        ),
        odd_estimate=None,
        odd_99_including_compilation=None,
    )
    if admitted:
        lo, hi = probability_interval(
            clicks, admitted, PROTOCOL["family_size"], PROTOCOL["family_error"], True
        )
        out.update(
            odd_estimate=round(1 - 2 * clicks / admitted, 8),
            odd_99_including_compilation=[
                max(0, round(lo - eps, 10)),
                min(1, round(hi + eps, 10)),
            ],
        )
    return out


def run(archive):
    census, w, third, cut = selected_geometry(archive)
    table = prepare_paths()
    eligible = [
        key for key in table if tuple(CHARGE_THIRDS[t] for t in key) == (0, 1, 1)
    ]
    check(len(eligible) == 9 and len(table) == 125, "Wrong incoming probability")
    inst, cal = compiled_instruments()
    eps = cal["conservative_odd_systematic_allowance"]
    arms = {}
    for stage, where in (
        ("forward", "home"),
        ("withheld", "home"),
        ("inverse", "home"),
        ("inverse", "donor"),
    ):
        rec = acquire(stage, "independent", where, w, cut, table, inst, eps)
        check(
            rec["incoming_admission_99"][0]
            <= 9 / 125
            <= rec["incoming_admission_99"][1],
            "Incoming charge herald outside its simultaneous interval",
        )
        check(
            rec["colour_admitted"]
            == (
                0
                if stage != "forward" and where == "home"
                else rec["incoming_heralded"]
            ),
            "Colour admission and physical transfer disagree",
        )
        if rec["colour_admitted"]:
            lo, hi = rec["odd_99_including_compilation"]
            check(
                lo <= 1 / 3 <= hi,
                "Simulated same-copy colour comparison differs from prediction",
            )
        arms[stage if where == "home" else "inverse_at_donor"] = rec
    controls = {
        name: acquire("forward", name, "home", w, cut, table, inst, eps)
        for name in ("antisymmetric", "symmetric")
    }
    check(
        controls["antisymmetric"]["odd_99_including_compilation"][0]
        > 0.5
        > controls["symmetric"]["odd_99_including_compilation"][1],
        "Colour controls failed",
    )
    return dict(
        schema="oph.ow12.joint-native-winding-colour.v1",
        run=census["run"],
        release=census["release"],
        native_manifest_sha256=EXPECTED_MANIFEST,
        custody_receipt_sha256=CUSTODY,
        perimeter_receipt_sha256=census["neutral_cut_receipt_sha256"],
        protocol=PROTOCOL,
        observers=dict(
            home=w["home"],
            donor=w["donor"],
            stationary=third["owner"],
            booked_mouths_home_donor=w["booked_home_and_donor_mouths"],
            adjacent_mouths_home_stationary=[third["home_mouth"], third["peer_mouth"]],
        ),
        original_home_contour=cut,
        original_forward_home_charge_change_thirds=1,
        exact_five_level_input_words=125,
        exact_joint_incoming_charge_herald="9/125",
        exact_odd_given_forward_and_two_colours="1/3",
        port_calibration=cal,
        stages=arms,
        controls=controls,
        scope="Three independently referenced original singles, one source-selected booking and one adjacent stationary stock. The original archive supplies the addresses, charges and reciprocal perimeter. Fresh matched replicas supply same-copy joint winding/colour counts. Withholding and inversion have their own terminal local readouts; a colour refusal leaves the symmetry weight unread.",
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--archive", type=Path, default=ARCHIVE)
    modes = cli.add_mutually_exclusive_group(required=True)
    modes.add_argument("--write", action="store_true")
    modes.add_argument("--verify", action="store_true")
    args = cli.parse_args()
    data = run(args.archive)
    raw = (json.dumps(data, indent=2) + "\n").encode()
    if args.write:
        OUTPUT.write_bytes(raw)
    else:
        check(OUTPUT.read_bytes() == raw, "Same-copy acquisition changed")
    for name, arm in {**data["stages"], **data["controls"]}.items():
        print(
            name,
            arm["incoming_heralded"],
            arm["colour_admitted"],
            arm["equal_clicks"],
            arm["odd_99_including_compilation"],
        )
    print(sha256(raw).hexdigest())
