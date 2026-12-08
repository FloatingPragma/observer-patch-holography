"""Exact local-state bridge from complete Collider receipts; no archive is rewritten.

Run from any directory with Python and SymPy. The default verifies the retained
receipt and result. --write is an explicit reconstruction of result.json. The
finite matrices are an implementation audit, not sampled particle histories.
"""

import argparse
from collections import Counter
from fractions import Fraction
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
import sys

sys.dont_write_bytecode = True
import sympy as sp

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[5]
sys.path.insert(0, str(ROOT))
from model.candidate_laws.reciprocal_seam.electric import (  # noqa: E402
    CHARGE_THIRDS, ElectricField, repair_terms, swap_term,
)
from model.experiments.joined_seam.replay import LOADS  # noqa: E402


def require(value, message):
    if not value:
        raise ValueError(message)


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def exact(value):
    return sp.Rational(str(value))


def word(term):
    return (term["left"], term["right"], term["changeThirds"],
            term["coin"], term["collar"])


def native_word(term):
    return (term.left, term.right, term.flux, *(term.collar or (None, None)))


def column_terms(column):
    result = {}
    for term in column["terms"]:
        w = word(term)
        require(w not in result, "Duplicate retained native output word")
        result[w] = sp.Rational(term["amplitudeHalves"], 2)
    return result


def local_density(terms, endpoint):
    """Trace peer, link and collar. Terms contain amplitudes, not draws."""
    rho = sp.zeros(7)
    for a, ca in terms.items():
        for b, cb in terms.items():
            reference_a = a[:endpoint] + a[endpoint + 1:]
            reference_b = b[:endpoint] + b[endpoint + 1:]
            if reference_a == reference_b:
                rho[a[endpoint], b[endpoint]] += ca * sp.conjugate(cb)
    return sp.simplify(rho)


def cross_local_density(left, right, endpoint):
    rho = sp.zeros(7)
    for a, ca in left.items():
        for b, cb in right.items():
            if a[:endpoint] + a[endpoint + 1:] == b[:endpoint] + b[endpoint + 1:]:
                rho[a[endpoint], b[endpoint]] += ca * sp.conjugate(cb)
    return sp.simplify(rho)


def check_columns(receipt):
    require(tuple(LOADS) == (0, 1, 1, 1, 1, 1, 2), "Changed calibrated load alphabet")
    require(tuple(CHARGE_THIRDS) == (0, 1, 1, 1, 0, -3, -3), "Changed electric calibration")
    columns = {(c["operation"], *c["input"]): column_terms(c) for c in receipt["columns"]}
    require(len(columns) == len(receipt["columns"]) == 147, "Incomplete native column receipt")
    counts = Counter()
    for a, b in product(range(7), repeat=2):
        for operation in ("repair", "exchange", "withhold"):
            key = (operation, a, b)
            require(key in columns, "A native operation/input is missing")
            terms = columns[key]
            if operation == "repair" and (a, b) in ((0, 6), (6, 0)):
                contrast = LOADS[a] - LOADS[b]
                expected = {(x, y, CHARGE_THIRDS[x] - CHARGE_THIRDS[a], coin, contrast): amp
                            for coin in (0, 1)
                            for x, y, amp in ((4, 5, sp.Rational(1, 2)), (5, 4, -sp.Rational(1, 2)))}
            else:
                x, y = (b, a) if operation == "exchange" else (a, b)
                expected = {(x, y, CHARGE_THIRDS[x] - CHARGE_THIRDS[a], None, None): sp.Integer(1)}
            require(terms == expected, f"Collider {key} disagrees with the declared exact law")
            if operation == "repair":
                native = {native_word(t): sp.sympify(t.amplitude) for t in repair_terms(a, b)}
                require(terms == native, f"Collider and Reciprocal Seam disagree at {key}")
            elif operation == "exchange":
                t = swap_term(a, b)
                require(terms == {native_word(t): sp.Integer(1)}, "Exchange implementations disagree")
            require(sum(sp.conjugate(v) * v for v in terms.values()) == 1, "Column weight not one")
            for (x, y, current, _, _), amp in terms.items():
                require(LOADS[x] + LOADS[y] == LOADS[a] + LOADS[b], "Load not conserved")
                require(CHARGE_THIRDS[x] + CHARGE_THIRDS[y] == CHARGE_THIRDS[a] + CHARGE_THIRDS[b],
                        "Electric charge not conserved")
                require(current == CHARGE_THIRDS[x] - CHARGE_THIRDS[a], "Signed Gauss current mismatch")
            counts[operation] += 1

    # Reconstruct the full blank-input isometry with all native output records.
    outputs = sorted({w for (op, _, _), ts in columns.items() if op == "repair" for w in ts}, key=str)
    output_index = {w: i for i, w in enumerate(outputs)}
    W = sp.SparseMatrix(len(outputs), 49, {})
    for a, b in product(range(7), repeat=2):
        for w, amplitude in columns[("repair", a, b)].items():
            W[output_index[w], 7 * a + b] = amplitude
    require(W.H * W == sp.eye(49), "The retained native blank-input map is not an isometry")
    return columns, {"counts": dict(counts), "repair_isometry_shape": list(W.shape),
                     "repair_gram_is_identity": True, "exact_conservation_on_every_term": True}


def check_selector():
    descents = []
    for a, b, x, y in product(range(3), repeat=4):
        if x + y == a + b and x * x + y * y < a * a + b * b:
            descents.append([a, b, x, y])
    require(descents == [[0, 2, 1, 1], [2, 0, 1, 1]], "Unexpected ternary strict descent")
    require(not any(1 in row[:2] for row in descents), "A load-one input can strictly descend")
    load = sp.diag(*(int(n == 1) for n in LOADS))
    charge = sp.diag(*(int(q == -3) for q in CHARGE_THIRDS))
    Q = load * charge
    require((load.rank(), charge.rank(), Q.rank()) == (5, 2, 1), "The joint meter is not rank one")
    require(Q == sp.diag(0, 0, 0, 0, 0, 1, 0), "Unexpected selected stock line")
    return Q, {"strict_descents_on_load_pairs": descents, "tested_load_transitions": 81,
               "load_reader_rank": 5, "charge_reader_rank": 2, "joint_reader_rank": 1,
               "selected_stock": 5}


def check_births(columns, Q):
    rows = []
    for source in ((6, 0), (0, 6)):
        terms = columns[("repair", *source)]
        unread = [local_density(terms, side) for side in (0, 1)]
        require(all(rho == sp.diag(0, 0, 0, 0, sp.Rational(1, 2), sp.Rational(1, 2), 0)
                    for rho in unread), "Unread birth has been mistaken for a sharp endpoint")
        heralds = []
        for flux in sorted({w[2] for w in terms}):
            selected = {w: amp for w, amp in terms.items() if w[2] == flux}
            weight = sum(sp.conjugate(amp) * amp for amp in selected.values())
            require(weight == sp.Rational(1, 2), "Incomplete or unbalanced flux herald")
            endpoints = [side for side in (0, 1) if all(w[side] == 5 for w in selected)]
            require(len(endpoints) == 1, "Herald does not identify exactly one charged endpoint")
            side = endpoints[0]
            conditional = local_density(selected, side) / weight
            require(conditional == Q, "Charged single has a component outside the rank-one line")
            # Withhold formation at the same source. Charge alone would wrongly accept
            # the double; the complete meter rejects both source endpoints.
            untouched = columns[("withhold", *source)]
            accepts = [sp.trace(Q * local_density(untouched, end)) for end in (0, 1)]
            require(accepts == [0, 0], "Inactive source passes the charged-single reader")
            heralds.append({"current_thirds": flux, "charged_endpoint": side,
                            "unconditional_weight": str(weight), "conditional_local_rank": 1,
                            "conditional_acceptance": "1", "withhold_acceptance": ["0", "0"]})
        require(sum(exact(h["unconditional_weight"]) for h in heralds) == 1, "Herald denominator lost")
        rows.append({"source": list(source), "unread_endpoint_ranks": [r.rank() for r in unread],
                     "heralds": heralds})
    return rows


def check_free_services(columns, Q):
    matrix_units = 0
    sharp_columns = 0
    for side in (0, 1):
        def column(peer):
            return columns[("repair", 5, peer)] if side == 0 else columns[("repair", peer, 5)]
        for peer in range(7):
            terms = column(peer)
            require(local_density(terms, side) == Q, "A sharp peer changes the entire local state")
            require(all(w[2] == 0 for w in terms), "A quiet charged contact has nonzero seam current")
            sharp_columns += 1
        # Every peer off-diagonal is retained. No peer measurement or pinching is
        # inserted. Linearity then permits any peer state and a tensor reference.
        for left, right in product(range(7), repeat=2):
            reduced = cross_local_density(column(left), column(right), side)
            require(reduced == (Q if left == right else sp.zeros(7)),
                    "Native quiet kernel fails an off-diagonal peer matrix unit")
            matrix_units += 1
    return {"charged_input_columns": sharp_columns, "peer_matrix_units": matrix_units,
            "quiet_local_density": "rank-one joint load-and-charge projector",
            "intermediate_observer_read_or_reset": False,
            "reference_extension": "linearity and finite purification theorem",
            "finite_prefix_extension": "induction over completed native services"}


def check_instrument(receipt, columns):
    rows = []
    for instrument in receipt["instruments"]:
        orientation = instrument["orientation"]
        source = (6, 0) if orientation == "double_to_vacancy" else (0, 6)
        require(orientation in ("double_to_vacancy", "vacancy_to_double"), "Unexpected orientation")
        labels = instrument["labels"]
        native_labels = {w[:3] for w in columns[("repair", *source)]}
        require({tuple(row) for row in labels} == native_labels, "Compiled code is disconnected from native outputs")
        cert = instrument["certificate"]
        require(cert["selectiveUnits"] == 16 and cert["spectatorUnits"] == 64,
                "Incomplete selective/spectator certificate")
        require(cert["stagingCollarReturnsBlank"] and all(x["survives"] and x["collarRestored"]
                for x in cert["eigeninputs"]), "Unified staging changes an eigeninput")
        branches = instrument["branches"]
        require([b["herald"] for b in branches] == [0, 1, "refused"], "Herald/refusal branch omitted")
        require(sum(exact(b["weight"]) for b in branches) == 1, "Incomplete unified herald total")
        for b in branches:
            herald = b["herald"]
            weight = sp.Rational(1, 2) if herald != "refused" else sp.Integer(0)
            require(exact(b["weight"]) == weight, "Unified herald weight mismatch")
            expected = [sp.Integer(0)] * 8
            if herald != "refused":
                expected[6 * herald] = weight
                require(labels[herald][0] == 5 or labels[herald][1] == 5,
                        "Unified flux branch fails to identify a charged single")
            require([exact(v) for v in b["density"]] == expected, "Post-herald code density mismatch")
            require(b["journal"][-1]["outcome"] == herald, "Lost complete observer journal")
            for arm in ("repeated", "exchanged"):
                readings = b[arm]
                require([x["outcome"] for x in readings] == [0, 1, "refused"], "Read branch omitted")
                desired = herald if arm == "repeated" else (1 - herald if herald != "refused" else "refused")
                require(sum(exact(x["weight"]) for x in readings) == weight, "Selective weight lost")
                for x in readings:
                    require(exact(x["weight"]) == (weight if x["outcome"] == desired else 0),
                            "Actual unified instrument fails the sharp-reader/exchange comparison")
        rows.append({"orientation": orientation, "native_code_labels": labels,
                     "herald_weights": ["1/2", "1/2", "0"],
                     "conditional_repeated_acceptance": "1",
                     "conditional_exchanged_same_owner_acceptance": "0",
                     "native_quiet_bridge": "exact material-column restriction; repeated read alone is not evolution"})
    require(len(rows) == 2 and len({r["orientation"] for r in rows}) == 2, "Missing source orientation")
    return rows


def check_controls(columns, Q):
    changed = []
    for peer in range(7):
        native = sp.trace(Q * local_density(columns[("repair", 5, peer)], 0))
        swap = sp.trace(Q * local_density(columns[("exchange", 5, peer)], 0))
        require(native == 1, "Native contact fails persistence")
        require(swap == int(peer == 5), "Reader cannot resolve the changed law")
        changed.append({"peer_stock": peer, "native_acceptance": str(native), "exchange_acceptance": str(swap)})
    X = sp.Matrix([[0, 1], [1, 0]])
    U = (sp.eye(2) + sp.I * X) / sp.sqrt(2)
    F = sp.diag(1, 0)
    require(sp.simplify(U.H * U) == sp.eye(2), "Half exchange is not unitary")
    half = sp.simplify(U * F * U.H)
    pinched = sp.diag(half[0, 0], half[1, 1])
    intact = sp.simplify(sp.trace(F * U.H * half * U))
    unread = sp.simplify(sp.trace(F * U.H * pinched * U))
    require((half[0, 0], intact, unread) == (sp.Rational(1, 2), 1, sp.Rational(1, 2)),
            "Half exchange control or unread phase sensitivity failed")
    # A phase-changing example must fail for the unread pair. This keeps the
    # rank-one theorem from becoming a claim about every charge sector.
    return {"sharp_peer_controls": changed, "distinguishable_exchange_controls": 6,
            "half_exchange_original_owner_acceptance": "1/2",
            "inverse_half_exchange_intact_acceptance": "1",
            "inverse_half_exchange_after_unread_location_acceptance": "1/2"}


def check_source_free_field():
    # Exact incidence identity on a three-owner face. Every cut is checked;
    # this does not turn the finite field stepping convention into a lifetime.
    field = ElectricField(((0, 1), (1, 2), (0, 2)), {(0, 1): 1}, faces=((0, 1, 2),))
    regions = [tuple(i for i in range(3) if mask & (1 << i)) for mask in range(8)]
    before = [field.enclosed(region) for region in regions]
    seam_before = [field.read(*e) for e in ((0, 1), (1, 2), (2, 0))]
    for _ in range(3):
        field.step(Fraction(1, 3))
        require([field.enclosed(region) for region in regions] == before, "Source-free update changes a closed cut")
    require([field.read(*e) for e in ((0, 1), (1, 2), (2, 0))] != seam_before,
            "Field control did not change any seam")
    return {"closed_cuts": 8, "steps": 3, "all_closed_cut_charges_unchanged": True,
            "individual_seams_changed": True, "elapsed_time_inferred": False}


def audit_previous_receipts():
    selector = json.loads((HERE.parent / "quiet-selector.json").read_text())
    profile = json.loads((HERE.parent / "charged-profile.json").read_text())
    counts = selector["level202_observer_records"]["counts"]
    require(counts["complete births confirmed by blind terminal pointers"] == counts["complete strict births"] == 414,
            "Prior camera count changed")
    require(counts["later charged-owner quiet contacts"] == 367 and
            counts["later contacts whose moved branch is visible to the charged-owner meter"] == 304,
            "Prior discriminating-contact count changed")
    rows = profile["off_menu_references"]["rows"]
    require(len(rows) == profile["heralds_per_preparation"] == 74, "Prior full-herald profile changed")
    require(all(row["native_and_unread_quiet"] == row["herald"] for row in rows), "Prior native tag changed")
    require(all(sum(exact(p) for _, p, _ in row["half_exchange"]) == 1 for row in rows),
            "Prior changed-law profile denominator incomplete")
    moved = sum(row["rigid_exchange"] != row["herald"] for row in rows)
    spread = sum(len(row["half_exchange"]) > 1 for row in rows)
    require(moved == spread == 39, "Prior moving/spreading controls changed")
    return {"status": "bound prior receipts, not an independent archive reacquisition",
            "camera_complete_births": 414, "camera_later_contacts": 367,
            "camera_distinguishable_contacts": 304, "matched_heralds": 74,
            "matched_native_retained": 74, "matched_full_exchange_moved": 39,
            "matched_half_exchange_spread": 39}


def self_test(receipt):
    """Meaningful failure controls: changed law, missing outcome, wrong reader."""
    failed = []
    altered = json.loads(json.dumps(receipt))
    for row in altered["columns"]:
        if row["operation"] == "repair" and row["input"] == [5, 4]:
            row["terms"] = [{"left": 4, "right": 5, "amplitudeHalves": 2,
                             "coin": None, "collar": None, "changeThirds": 3}]
    try:
        check_columns(altered)
    except ValueError:
        failed.append("quiet full swap rejected")
    altered = json.loads(json.dumps(receipt))
    altered["instruments"][0]["branches"].pop(1)
    columns, _ = check_columns(receipt)
    try:
        check_instrument(altered, columns)
    except ValueError:
        failed.append("omitted positive-weight herald rejected")
    charge_only = sp.diag(*(int(q == -3) for q in CHARGE_THIRDS))
    untouched = columns[("withhold", 6, 0)]
    require(sp.trace(charge_only * local_density(untouched, 0)) == 1 and charge_only.rank() == 2,
            "Charge-only counterexample no longer exercises the false identification")
    failed.append("charge-only reader exposes a false inactive-source acceptance")
    require(len(failed) == 3, "A checker failure control did not trigger")
    return failed


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true", help="write explicitly reconstructed result.json")
    args = parser.parse_args()
    receipt = json.loads((HERE / "instrument.json").read_text())
    require(receipt["schema"] == "oph.row4.full-local-state.v1", "Unexpected receipt schema")
    columns, material = check_columns(receipt)
    Q, selector = check_selector()
    sources = [HERE / name for name in ("acquire.mjs", "check.py", "instrument.json", "RankOnePersistence.lean")]
    sources += [HERE.parent / name for name in ("QuietSelector.lean", "QUIET_SELECTOR.md",
                                                "quiet-selector.json", "charged-profile.json")]
    sources += [ROOT / name for name in ("model/candidate_laws/reciprocal_seam/electric.py",
                                         "model/experiments/joined_seam/replay.py")]
    result = {"schema": "oph.row4.full-local-state-result.v1",
              "evidence_kind": "retrospective exact finite quantum implication and implementation audit",
              "source_sha256": {str(p.relative_to(ROOT)): digest(p) for p in sources},
              "material_columns": material, "sharp_selector_and_meter": selector,
              "native_births": check_births(columns, Q), "free_services": check_free_services(columns, Q),
              "unified_instrument": check_instrument(receipt, columns),
              "changed_law_controls": check_controls(columns, Q),
              "source_free_field": check_source_free_field(), "previous_receipts": audit_previous_receipts(),
              "checker_failure_controls": self_test(receipt),
              "disposition": {"scientific_claim": "heralded charged single retains its complete local stock state in native primary free evolution",
                              "unread_pair_claim": False, "physical_lifetime_claim": False,
                              "upstream_full_mark_claim": False, "prospective_task_registration_claim": False}}
    rendered = json.dumps(result, indent=2, sort_keys=True) + "\n"
    target = HERE / "result.json"
    if args.write:
        target.write_text(rendered)
        print("Wrote the exact local-state result with complete native/herald/control denominators.")
    else:
        require(target.read_text() == rendered, "Saved local-state result differs")
        print("Verified 147 native columns, four heralds, 98 peer matrix units and all discriminating controls.")


if __name__ == "__main__":
    main()
