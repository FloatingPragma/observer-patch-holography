"""Audit the different observer populations counted by the electric particle catalogues."""

import argparse
from collections import Counter, defaultdict
import json
from pathlib import Path

import numpy as np

from .settled import AUDITS, check, digest, verified_json
from .sphere_scale import read_inputs


HERE = Path(__file__).resolve().parent
CATALOGUES = HERE.parent / "openwave" / "flux_settling_20261203" / "excitation_catalogue"
PAYLOADS = ("vacant_or_double", "prepared_five_code_single", "formed_weak_pair_half")
CHARGES = (-3, 0, 1)
STOCK_SIGNATURES = [(PAYLOADS[0], 0, 0, 0, 0), (PAYLOADS[0], 2, 2, -3, -3)]
STOCK_SIGNATURES += [(PAYLOADS[1], 1, 1, q, q) for q in CHARGES]
STOCK_SIGNATURES += [(PAYLOADS[2], i, 1, q, f) for i, q in ((0, 0), (2, -3)) for f in (-3, 0)]


def shell(manifest, archive, case):
    rel = f"{manifest['run']}/material/{case}"
    return verified_json(archive / rel, manifest["files"][rel]["sha256"])


def mounted_keys(archive, manifest):
    rel = f"{manifest['run']}/material/keys.u64"
    path = archive / rel
    check(path.stat().st_size == manifest["files"][rel]["bytes"] == 8*manifest["owners"], "Wrong key extent")
    return np.memmap(path, mode="r", dtype="<u8", shape=(manifest["owners"],))


def raw_signatures(rows, fields):
    actual = Counter((PAYLOADS[int(a[2])], int(a[0]), int(a[1]), int(q[5]), int(q[6]))
                     for a, q in zip(rows, fields, strict=True))
    check(actual.keys() <= set(STOCK_SIGNATURES), "Unregistered sharp stock signature")
    return [actual[key] for key in STOCK_SIGNATURES]


def small_replay(raw, ids):
    rows, electric, graph, reverse = (raw[name] for name in
        ("rows.u8", "electric.i8", "neighbors.u32", "reverse.u8"))
    ledger = raw_signatures(rows[ids], electric[ids])
    pair_menu = Counter()
    for owner in ids:
        row = rows[owner]
        if row[2] != 2:
            continue
        slot = int(row[3])
        partner = int(graph[owner, slot])
        return_slot = int(reverse[owner, slot])
        check(int(graph[partner, return_slot]) == owner and partner != owner, "Wrong primary partner")
        other = rows[partner]
        check(other[2] == 2 and other[3] == return_slot and int(row[4+slot]) >> 4 == 1
              and int(other[4+return_slot]) >> 4 == 1 and sorted((row[0], other[0])) == [0, 2]
              and row[1] == other[1] == 1 and sorted((electric[owner, 6], electric[partner, 6])) == [-3, 0]
              and int(electric[owner, slot])+int(electric[partner, return_slot]) == 0,
              "Primary pairing or electric sign disagrees")
        if partner < owner:
            continue
        if row[22] != 1:
            pair_menu["no_terminal"] += 1
            continue
        route = int(row[23])
        receiver = int(graph[owner, route])
        receiver_slot = int(reverse[owner, route])
        outcome, raw_outcome = int(row[36]) & 1, int(row[35]) & 1
        check(rows[receiver, 37+receiver_slot] == 16 + 2*raw_outcome + outcome,
              "Terminal receiver does not corroborate the source")
        route_kind = "original_partner" if receiver == partner else "distinct_third"
        pair_menu[route_kind] += 1
        if route_kind == "distinct_third":
            axis = int(row[34]) % 4
            pair_menu[("third_lower_z" if outcome == 0 else "third_upper_z") if axis == 2 else "third_transverse"] += 1
    return ledger, dict(sorted(pair_menu.items()))


def check_terminal_witness(register, label, coords, raw):
    """Compare both ends of birth and three paired copies of the booked Z."""
    rows, electric, graph, reverse, core = (raw[name] for name in
        ("rows.u8", "electric.i8", "neighbors.u32", "reverse.u8", "core-mask.u8"))
    source, partner, receiver = (register[k] for k in ("row_index", "partner_row", "receiver_row"))
    s, back = (register[k] for k in ("first_slot", "partner_slot"))
    r, p = (rows[i] for i in (source, partner))
    slot = int(r[23])
    recv_slot = int(reverse[source, slot])
    bit = int(r[36]) & 1
    partner_axis = int(r[34]) // 4
    check(len({source, partner, receiver}) == 3 and all(core[i, 0] == 1 for i in (source, partner, receiver))
          and all(str(coords(i)) == register[k] for i, k in zip((source, partner, receiver),
                                                               ("station", "partner", "receiver"), strict=True)),
          "Wrong terminal parties")
    check(graph[source, s] == partner and graph[partner, back] == source
          and reverse[source, s] == back and reverse[partner, back] == s and r[3] == s and p[3] == back
          and r[2] == p[2] == 2 and r[1] == p[1] == 1 and sorted((r[0], p[0])) == [0, 2]
          and int(r[4+s]) >> 4 == int(p[4+back]) >> 4 == 1
          and int.from_bytes(r[8+2*s:10+2*s], "little") == register["formation_rank"]
          == int.from_bytes(p[8+2*back:10+2*back], "little"), "Wrong terminal witness birth")
    left, right = (electric[i] for i in (source, partner))
    check(sorted((left[6], right[6])) == [-3, 0] and left[s] == -int(right[back])
          and left[s] == int(left[6])-int(left[5]) == register["primary_flux_thirds"]
          and int(left[6]) == register["settled_charge_thirds"], "Wrong primary sharp charge")
    check(r[22] == 1 and graph[source, slot] == receiver and graph[receiver, recv_slot] == source
          and reverse[receiver, recv_slot] == slot
          and int(r[34]) % 4 == 2 and ("XYZ"[partner_axis]) == register["partner_axis"]
          and bit == register["corrected_active"] == int(label == "upper_z")
          and rows[receiver, 37+recv_slot] == 16+2*(int(r[35]) & 1)+bit
          and p[46] == (int(r[35]) >> 1)+2*(int(r[36]) >> 1),
          "Terminal analyser or corroborating rows disagree")
    booked, heard = electric[source], electric[receiver]
    check(booked[7] == slot and heard[7] == recv_slot
          and tuple(map(int, booked[3:5])) == (register["booked_outward_thirds"], register["booked_returned_thirds"])
          and tuple(map(int, heard[3:5])) == (register["receiver_outward_thirds"], register["receiver_returned_thirds"])
          and all(int(booked[k]) == -int(heard[k]) for k in (3, 4)) and booked[4] == booked[slot],
          "Registered separate idle swap and return do not agree")
    return {k: register[k] for k in ("station", "partner", "receiver", "component_id",
                                     "settled_charge_thirds", "formation_rank")} | {
        "terminal_Z": label, "terminal_trial": int(r[29]),
        "terminal_branch_sharp_charge_thirds": -3 if bit == 0 else 0}


def measure(archive):
    census = json.loads((HERE / "sphere_census.json").read_text())
    defects = json.loads((HERE / "defects.json").read_text())
    provenance = json.loads((HERE / "provenance.json").read_text())
    settled = json.loads((HERE / "settled.json").read_text())
    audits = verified_json(archive / "audits.json", AUDITS)
    check(len({j["release"] for j in (census, defects, provenance, settled, audits)}) == 1, "Mixed release")
    output = {}
    open_prior = {case["run"]: case for case in defects["runs"]}
    for name, pin in provenance["runs"].items():
        manifest, geometry, raw, _ = read_inputs(archive, name, provenance)
        check(pin["manifest_sha256"] == audits["verified_manifests_sha256"][name]
              == settled["runs"][name]["manifest_sha256"], "Published manifest mismatch")
        owners = manifest["reporting_owners"]
        case = {"manifest_sha256": pin["manifest_sha256"], "reporting_owners": owners}
        if name in census["complete_spheres"]:
            prior = census["complete_spheres"][name]
            electric = shell(manifest, archive, "electric-summary.json")
            initial = shell(manifest, archive, "summary.json")
            strict = electric["counts"]["strict_seams"]
            check(pin["manifest_sha256"] == prior["manifest_sha256"]
                  and owners == prior["owners"] and initial["strict_all_owners"] == strict
                  and prior["formed_halves_charge_minus_e_zero"] == [strict, strict]
                  and prior["retained_singles"] + 2*strict + prior["terminal_nonunit"] == owners,
                  "Complete sphere stock totals differ")
            case.update({"strict_repair_pairs": strict, "formed_charge_minus_e_zero": [strict, strict],
                         "retained_singles": prior["retained_singles"],
                         "retained_plus_e_over_3": prior["retained_plus_e_over_3"]})
            if geometry["level"] <= 4:
                counts, routes = small_replay(raw, range(owners))
                check(sum(counts) == owners and sum(counts[2:5]) == prior["retained_singles"]
                      and counts[4] == prior["retained_plus_e_over_3"]
                      and counts[5]+counts[7] == counts[6]+counts[8] == strict
                      and sum(routes.get(k, 0) for k in ("no_terminal", "original_partner", "distinct_third")) == strict,
                      "Direct small-sphere replay differs")
                case.update({"sharp_stock_counts": counts, "terminal_dispositions_on_strict_repair_pairs": routes})
        elif name == "level15-patch":
            ids = np.flatnonzero(raw["core-mask.u8"][:, 0])
            counts = raw_signatures(raw["rows.u8"][ids], raw["electric.i8"][ids])
            check(len(ids) == owners and counts[4] == census["level15_patch"]["retained_plus_e_over_3"]
                  and [counts[5]+counts[7], counts[6]+counts[8]]
                  == census["level15_patch"]["formed_halves_charge_minus_e_zero"], "Patch replay differs")
            case["sharp_stock_counts"] = counts
        else:
            base = int(geometry["address_base"])
            keys = mounted_keys(archive, manifest)
            idx = CATALOGUES / f"{name}.json"
            prior = open_prior[name]
            check(digest(idx) == prior["excitation_census_sha256"], "Catalogue index differs from prior full audit")
            indexed = json.loads(idx.read_text())
            verification = json.loads((CATALOGUES / f"{name}-verification.json").read_text())
            check(verification["index_sha256"] == digest(idx) and indexed["native_manifest_sha256"] == pin["manifest_sha256"]
                  and verification["complete_reporting_stock_census"] == owners == indexed["reporting_owners"]
                  and all(sha == manifest["files"][f"{name}/material/{k}"]["sha256"]
                          for k, sha in indexed["native_stock_inputs_sha256"].items()), "Catalogue provenance differs")
            counts = {}
            for row in indexed["native_stocks"]:
                identity = tuple(row[col] for col in ("payload", "initial_load", "settled_load",
                                                     "initial_charge_thirds", "settled_charge_thirds"))
                check(identity not in counts, "Duplicate stock census category")
                exemplar = row["representative"]
                i = exemplar["row_index"]
                native = raw["rows.u8"][i]
                q = raw["electric.i8"][i]
                check(raw["core-mask.u8"][i, 0] == 1 and str(base+int(keys[i])) == exemplar["station"]
                      and (PAYLOADS[int(native[2])], int(native[0]), int(native[1]), int(q[5]), int(q[6])) == identity,
                      "Mounted example does not match its observation class")
                counts[identity] = row["owners"]
            check(set(counts) == set(STOCK_SIGNATURES) and sum(counts.values()) == owners, "Bad stock partition")
            ordered = [counts[k] for k in STOCK_SIGNATURES]
            core = prior["core"]
            minus, neutral = ordered[5]+ordered[7], ordered[6]+ordered[8]
            check((owners, minus, neutral, ordered[4]) == (core["origins"], core["formed_half_negative_e"],
                  core["formed_half_neutral"], core["retained_single_plus_e_over_3"]), "Independent pooled join differs")
            scope = indexed["totals"]
            dis = indexed["seam_dispositions"]
            lower, upper = (indexed["weak_branches"][label]["deliveries"] for label in ("lower_z", "upper_z"))
            check(sum(dis.values()) == scope["seams"] and scope["deliveries"] == dis["third_in_core"]
                  and scope["footprints"] == verification["complete_formation_census"]
                  and lower+upper <= scope["deliveries"], "Terminal population does not partition")
            shape_counts = defaultdict(lambda: [0]*4)
            for group in indexed["classes"]:
                for i, k in enumerate(("footprints", "third_receipts", "lower_z", "upper_z")):
                    shape_counts[group["shape"]][i] += group[k]
            check([sum(g[i] for g in shape_counts.values()) for i in range(4)] ==
                  [scope["footprints"], scope["deliveries"], lower, upper]
                  and all(g[2] and g[3] for g in shape_counts.values()), "Shape counts disagree")
            extras = minus+neutral-2*scope["seams"]
            check(extras >= abs(minus-neutral), "Impossible number of incomplete endpoint receipts")
            case.update({"sharp_stock_counts": ordered, "complete_footprints": scope["footprints"],
                         "strict_repair_pairs_on_complete_footprints": scope["seams"],
                         "formed_endpoints_not_on_complete_footprints": extras,
                         "possible_number_of_endpoints_whose_partner_is_outside_core_lower_upper":
                             [abs(minus-neutral), extras],
                         "terminal_dispositions_on_complete_footprint_seams": dis,
                         "third_lower_upper_transverse": [lower, upper, scope["deliveries"]-lower-upper],
                         "shape_footprints_third_lower_upper": dict(sorted(shape_counts.items())),
                         "raw_terminal_controls": [
                             check_terminal_witness(indexed["weak_branches"][label]["representative"], label,
                                                    lambda i: base+int(keys[i]), raw)
                             for label in ("lower_z", "upper_z")
                         ]})
        if name in audits["signed_detector_surveys"]:
            detector = audits["signed_detector_surveys"][name]
            binpath = archive / detector["counts"]
            path = detector["summary"]
            summary = verified_json(archive / path, audits["files"][path]["sha256"])
            check(summary["bin_sha256"] == audits["files"][detector["counts"]]["sha256"] == digest(binpath),
                  "Idle signed counts differ")
            with np.load(binpath, allow_pickle=False) as bin_file:
                counts = bin_file["formed_idle"]
                diag = {axis: counts[i, i].tolist() for i, axis in enumerate("XYZ")}
                check(diag == summary["formed_idle_equal_axis"]
                      == settled["runs"][name]["formed_idle_matched_axes"]["axes"], "Idle axis counts differ")
                case["idle_formed_terminal_axes_observations_raw_opposite_corrected_opposite"] = diag
                case["formed_idle_terminal_acquisitions_all_axis_pairs"] = int(counts[:, :, 0].sum())
        output[name] = case
    return {"release": provenance["release"],
            "stock_signature_fields": ["payload", "initial_load", "settled_load",
                                       "initial_charge_thirds", "settled_charge_thirds"],
            "stock_signatures": STOCK_SIGNATURES, "runs": output}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path)
    parser.add_argument("--output", type=Path, default=HERE / "particle-census-audit.json")
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    answer = json.dumps(measure(args.archive), indent=2, allow_nan=False)+"\n"
    if args.verify:
        check(answer == args.output.read_text(), "Particle census audit differs")
    else:
        args.output.write_text(answer)
