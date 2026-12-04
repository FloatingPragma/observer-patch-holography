"""Replay oriented guard admissions and their regional electric account on a Level 202 face."""

import argparse
from collections import Counter
from fractions import Fraction
from hashlib import sha256
from itertools import combinations, product
import json
from math import log
from pathlib import Path

from model.candidate_laws.reciprocal_seam.electric import (
    CHARGE_THIRDS, DOUBLE, ElectricField, VACANT, repair_terms, swap_term,
)
from model.experiments.joined_seam.replay import LOADS, WEAK_DOWN, WEAK_UP
from ....receipts import matches


HERE = Path(__file__).resolve().parent
RECEIPT = HERE / "six-face.json"
RIM_SOURCE = HERE.parents[2] / "row_30" / "active-face.json"
MANIFEST_SHA = "4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47"
CAMERA_SHA = "b2d6d94ff0977a06fd3d8d98edcb7b556595cbf7df7ab94b8fb0419928173de4"
PROJECTION_SHA = "ccefba85c62fcf784f9cd6928464a87e57f9d2d27a91eb3ec2016300294a44a2"
RIM = tuple(range(6))
PAIRS = tuple((i, j) for i, j in combinations(RIM, 2) if 2 <= j-i <= 4)
SIGNS = tuple(product((1, -1), repeat=2))


def require(condition, reason):
    if not condition:
        raise ValueError(reason)


def right(edge):
    return (edge + 1) % len(RIM)


def project(camera_path, manifest_path):
    camera_bytes, manifest_bytes = camera_path.read_bytes(), manifest_path.read_bytes()
    require(sha256(camera_bytes).hexdigest() == CAMERA_SHA, "Different released camera")
    require(sha256(manifest_bytes).hexdigest() == MANIFEST_SHA, "Different run manifest")
    camera, manifest = json.loads(camera_bytes), json.loads(manifest_bytes)
    require(camera["release"] == manifest["release"] == "20261203-electric-seams-v1"
            and camera["run"] == manifest["run"] == "level202-r3000", "Wrong preparation")
    material = manifest["files"]["level202-r3000/material/rows.u8"]["sha256"]
    require(camera["material_sha256"] == material, "Camera and run use different material")
    rows = {r[0]: r for r in camera["nodes"]}
    face = json.loads(RIM_SOURCE.read_bytes())["face"]
    outside = [next(p for p in rows[n][4] if p not in face) for n in face]
    require(len(set(outside)) == 6, "Reference owners must be distinct")
    seams = []
    for a, b in [(n, face[right(i)]) for i, n in enumerate(face)] + list(zip(face, outside)):
        departure, arrival = rows[a], rows[b]
        s, t = departure[4].index(b), arrival[4].index(a)
        wa, wb = departure[6][s], arrival[6][t]
        flux = [departure[8][s], arrival[8][t]]
        require(departure[5][s] == t and arrival[5][t] == s, "One-sided enrollment")
        require(departure[7][s] == arrival[7][t] > 0 and wa >> 4 in (0, 1),
                "Missing mutual booking")
        require(wb == ((wa & 240) | (wa & 3) << 2 | (wa >> 2 & 3))
                and flux[0] != -128 and flux[0] == -flux[1], "Different facing receipts")
        seams.append({"owners": [a, b], "rows": [departure[2], arrival[2]], "slots": [s, t],
                      "ports": [departure[3][s], arrival[3][t]], "rank": departure[7][s],
                      "original_guard_words": [wa, wb], "original_current_thirds": flux})
    return {"release": camera["release"], "run": camera["run"], "manifest_sha256": MANIFEST_SHA,
            "camera_sha256": CAMERA_SHA, "material_sha256": material,
            "offset_base": camera["key_offset_base"], "rim_then_exterior": seams}


def transition_table():
    """Reduce only the load pointer. Check every unresolved sharp branch before reduction."""
    transitions = {}
    for left, other in product(range(7), repeat=2):
        inputs = LOADS[left], LOADS[other]
        terms = repair_terms(left, other)
        strict = abs(inputs[0] - inputs[1]) == 2
        outcome = (1, 1) if strict else inputs
        require(sum(t.amplitude**2 for t in terms) == 1, "Incomplete material operation")
        require(all((LOADS[t.left], LOADS[t.right]) == outcome for t in terms), "Load transition")
        if strict:
            require(len(terms) == 4 and len({(t.collar[0], t.left) for t in terms}) == 4,
                    "Missing strict completion")
            for t in terms:
                require(t.collar[1] == inputs[0] - inputs[1] and t.amplitude**2 == Fraction(1, 4)
                        and {t.left, t.right} == {WEAK_UP, WEAK_DOWN}, "Incorrect signed completion")
                facing = [u for u in repair_terms(other, left)
                          if (u.left, u.right, u.collar) == (t.right, t.left,
                                                             (t.collar[0], -t.collar[1]))]
                require(len(facing) == 1 and facing[0].flux == -t.flux
                        and facing[0].amplitude**2 == t.amplitude**2, "Incorrect reciprocal write")
        else:
            t, = terms
            require((t.left, t.right, t.collar, t.flux) == (left, other, None, 0), "Quiet write")
        transitions[inputs] = outcome
    return transitions


def sweep(loads, order, transitions):
    reads = list(loads)
    births = {}
    for edge in order:
        peer = right(edge)
        opening = reads[edge], reads[peer]
        closing = transitions[opening]
        if closing != opening:
            births[edge] = (opening[0] - opening[1]) // 2
        reads[edge], reads[peer] = closing
    return births


def census(order, transitions):
    births_per_start = Counter()
    counts = {p: Counter() for p in PAIRS}
    for word in product(range(3), repeat=6):
        weight = 5**word.count(1)
        births = sweep(word, order, transitions)
        births_per_start[len(births)] += weight
        for i, j in combinations(sorted(births), 2):
            counts[i, j][births[i], births[j]] += weight
    total = sum(births_per_start.values())
    require(total == 7**6, "Incorrect source measure")
    pairs = []
    for pair, counter in counts.items():
        counts_by_sign = [counter[s] for s in SIGNS]
        admitted = sum(counts_by_sign)
        pairs.append({"edges": list(pair), "admitted_weights": counts_by_sign,
                      "likelihood_per_opening_sign": [str(Fraction(c, 49)) for c in counts_by_sign],
                      "conditional_orientation_law": [str(Fraction(c, admitted)) for c in counts_by_sign],
                      "joint_guard_probability": str(Fraction(admitted, total)),
                      "pair_absent_probability": str(Fraction(total-admitted, total)),
                      "both_births_and_fixed_weak_exits": str(Fraction(admitted, 4*total))})
    return {"edge_order": list(order), "birth_counts_zero_through_three":
            [births_per_start[n] for n in range(4)], "pairs": pairs}


def closure(face, exterior, order, signs, choices, *, loop=0, flips=()):
    """Read both sharp opening and closing cuts on the same pair of adjacent owners."""
    stocks = dict.fromkeys(face, WEAK_UP)
    stocks.update(dict.fromkeys(exterior, 1))
    for e, s in zip((1, 3), signs, strict=True):
        stocks[face[e]], stocks[face[right(e)]] = ((DOUBLE, VACANT) if s == 1 else (VACANT, DOUBLE))
    rim = [(face[e], face[right(e)]) for e in RIM]
    spokes = list(zip(face, exterior, strict=True))
    initial = dict.fromkeys(spokes, -1)
    flux = loop
    for e, edge in enumerate(rim):
        flux += CHARGE_THIRDS[stocks[face[e]]] + 1
        initial[edge] = flux
    require(flux == loop, "Unbalanced reference stocks")
    field = ElectricField(rim + spokes, initial, faces=[face])
    region = (face[2], face[3])
    crossings = [(face[2], face[1]), (face[3], face[4]),
                 (face[2], exterior[2]), (face[3], exterior[3])]

    def observe():
        for a in stocks:
            require(field.enclosed([a]) == CHARGE_THIRDS[stocks[a]], "Incorrect local balance")
        require({(a, b) for a, b, _ in field.boundary(region)} == set(crossings), "Missing cut edge")
        cut = [field.read(a, b) for a, b in crossings]
        require(all(field.read(a, b) == -field.read(b, a) for a, b in rim+spokes),
                "Cut is not reciprocal")
        return {"rim_stocks": [stocks[n] for n in face], "signed_rim": [str(field.read(*x)) for x in rim],
                "four_outward_crossings": list(map(str, cut)),
                "enclosed_thirds": str(sum(cut)),
                "region_stock_thirds": sum(CHARGE_THIRDS[stocks[n]] for n in region)}

    for edge in flips:
        a, b = rim[edge]
        transfer = swap_term(stocks[a], stocks[b], field.read(a, b))
        field.apply_term(a, b, transfer)
        stocks[a], stocks[b] = transfer.left, transfer.right
    opening = observe()
    records = []
    local_copies = []
    probability = Fraction(1)
    for edge in order:
        a, b = rim[edge]
        terms = repair_terms(stocks[a], stocks[b], field.read(a, b))
        if len(terms) > 1:
            label = choices.get(edge, (0, WEAK_UP))
            term, = [t for t in terms if (t.collar[0], t.left) == label]
            records.append([edge, term.collar[1] // 2, term.collar[0], term.left, term.right])
            if edge in (1, 3):
                facing, = [r for r in repair_terms(stocks[b], stocks[a], field.read(b, a))
                           if (r.collar, r.left, r.right) == ((term.collar[0], -term.collar[1]),
                                                             term.right, term.left)]
                require(facing.flux - facing.prior_flux == -(term.flux - term.prior_flux),
                        "Peers disagree on transferred charge")
                owner, local = (b, facing) if edge == 1 else (a, term)
                local_copies.append({"inside_owner": owner, "edge": edge,
                                     "inside_minus_outside_opening_load": local.collar[1],
                                     "coin": local.collar[0], "inside_closing_stock": local.left,
                                     "outward_flux_change_thirds": str(local.flux-local.prior_flux)})
        else:
            term, = terms
        probability *= Fraction(term.amplitude**2)
        field.apply_term(a, b, term)
        stocks[a], stocks[b] = term.left, term.right
    closing = observe()
    field.step(Fraction(1, 3))
    later = observe()
    magnetic_from_seams = {3*(Fraction(b)-Fraction(a)) for a, b in
                           zip(closing["signed_rim"], later["signed_rim"], strict=True)}
    require(len(magnetic_from_seams) == 1, "Six magnetic reconstructions disagree")
    return {"opening": opening, "births": records, "inside_endpoint_receipts": local_copies,
            "closing": closing, "after_face_step": later,
            "magnetic_from_changes": str(magnetic_from_seams.pop()), "branch_weight": str(probability)}


def intermittent_formation(opening_loads, order):
    """Same contacts, with a fair strict formation or held original pair on each eligible service."""
    total = 0
    for form in product((False, True), repeat=6):
        readings = list(opening_loads)
        births = set()
        for edge in order:
            peer = right(edge)
            if form[edge] and abs(readings[edge] - readings[peer]) == 2:
                readings[edge] = readings[peer] = 1
                births.add(edge)
        total += {1, 3} <= births
    return str(Fraction(total, 64))


def regional_comparison(face, exterior, order):
    labels = tuple(product((0, 1), (WEAK_UP, WEAK_DOWN)))
    distinguished = {}
    for a, b in product(labels, repeat=2):
        choices = {1: a, 3: b}
        arms = [closure(face, exterior, order, s, choices) for s in ((1, -1), (-1, 1))]
        for r in arms:
            require(r["branch_weight"] == "1/16" and {x[0] for x in r["births"]} == {1, 3},
                    "Missing successful branch")
        require(all(arms[0][key] == arms[1][key] for key in
                    ("closing", "after_face_step", "magnetic_from_changes")), "Closing records distinguish input")
        require([r["opening"]["enclosed_thirds"] for r in arms] == ["0", "-6"],
                "Opening records lose the source")
        if a == b == (0, WEAK_UP):
            distinguished = {"plus_minus": arms[0], "minus_plus": arms[1]}
    pair_rows = []
    for signs in SIGNS:
        native = closure(face, exterior, order, signs, {})
        blocked_or_admitted = [r[0] for r in native["births"]]
        flips = []
        for mask in ((), (1,), (1, 3)):
            r = closure(face, exterior, order, signs, {1: (1, WEAK_DOWN)}, flips=mask)
            flips.append(list(sorted(x[0] for x in r["births"])))
        pair_rows.append({"opening_signs": list(signs), "actual_birth_edges": blocked_or_admitted,
                          "birth_edges_no_swap_swap_first_swap_both": flips,
                          "changed_law_joint_birth_probability": intermittent_formation(
                              [LOADS[x] for x in native["opening"]["rim_stocks"]], order)})
    control = closure(face, exterior, order, (1, -1), {}, loop=1)
    base = distinguished["plus_minus"]
    require(Fraction(control["magnetic_from_changes"]) - Fraction(base["magnetic_from_changes"]) == -2,
            "Rim circulation control is invisible")
    return {"inside_offsets": [face[2], face[3]], "oriented_cut": [
                [face[2], face[1]], [face[3], face[4]], [face[2], exterior[2]], [face[3], exterior[3]]],
            "conditional_native_branches_per_orientation": 16,
            "all_16_matched_closing_words_equal_across_opposite_orientations": True,
            "example_both_coins_zero_and_left_weak_upper": distinguished, "pre_sweep_exchanges": pair_rows,
            "extra_unit_of_rim_circulation_magnetic_contrast_thirds": "-2",
            "orientation_entropy_nats_on_the_two_admitted_words": {
                "equal_preparation": log(2), "three_to_one_preparation": log(4) - 0.75*log(3),
                "increase_per_unit_transferred_from_dominant_word": log(3)}}


def replay(source):
    projected = json.dumps(source, sort_keys=True, separators=(",", ":")).encode()
    require(sha256(projected).hexdigest() == PROJECTION_SHA, "Original gateway projection changed")
    fixture = json.loads(RIM_SOURCE.read_bytes())
    seams = source["rim_then_exterior"]
    face = tuple(fixture["face"])
    require(source["camera_sha256"] == fixture["cameraSHA256"] == CAMERA_SHA
            and source["manifest_sha256"] == MANIFEST_SHA, "Unknown source")
    require([g["owners"] for g in seams[:6]] == [[face[i], face[right(i)]] for i in RIM]
            and [g["rank"] for g in seams[:6]] == fixture["archivedRanks"], "Registered geometry differs")
    require(len(seams) == 12 and [g["owners"][0] for g in seams[6:]] == list(face), "Reference geometry")
    order = sorted(RIM, key=lambda e: seams[e]["rank"])
    table = transition_table()
    return {"source": source, "opening_load_words": 3**6, "prior_denominator": 7**6,
            "sign_order": ["++", "+-", "-+", "--"], "prior_weight_each_pair_orientation": 49,
            "native": census(order, table), "reverse_order": census(order[::-1], table),
            "regional_comparison": regional_comparison(face, [g["owners"][1] for g in seams[6:]], order)}


def main():
    p = argparse.ArgumentParser(description=__doc__)
    mode = p.add_mutually_exclusive_group(required=True)
    mode.add_argument("--verify", action="store_true")
    mode.add_argument("--record", action="store_true")
    p.add_argument("--camera", type=Path)
    p.add_argument("--manifest", type=Path)
    args = p.parse_args()
    if bool(args.camera) != bool(args.manifest) or (args.record and not args.camera):
        p.error("Supply both original archive files to acquire a projection")
    saved = json.loads(RECEIPT.read_bytes()) if args.verify else {}
    source = project(args.camera, args.manifest) if args.camera else saved["source"]
    result = replay(source)
    if args.record:
        RECEIPT.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
    else:
        require(matches(RECEIPT, result), "Six-owner guard or regional readout differs from receipt")
        print("Verified the six-owner guard, every disjoint pair and the four-crossing electric account.")


if __name__ == "__main__":
    main()
