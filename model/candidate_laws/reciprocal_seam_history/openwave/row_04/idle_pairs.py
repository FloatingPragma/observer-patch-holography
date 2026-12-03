"""Read unpulsed booked weak pairs on the Level 10 sphere or certified Level 202 core."""

import argparse
from collections import Counter, defaultdict
from hashlib import file_digest
import json
from pathlib import Path

import numpy as np

from model.candidate_laws.reciprocal_seam.openwave.row_04.read_pairs import RUNS, check

HERE = Path(__file__).resolve().parent


def depths(row):
    return row[8:14].view("<u2")


def stock_at_close(home, graph, rows, core=None):
    """Reverse a whole-stock swap on every quiet 1,1 contact, in native order."""
    limit = 65535
    while True:
        row = rows[home]
        events = sorted(((int(d), s) for s, d in enumerate(depths(row)) if 0 < d < limit),
                        reverse=True)
        for depth, slot in events:
            contact = int(row[4 + slot])
            peer = int(graph[home, slot])
            if (contact >> 4 == 1 or contact == 5) and core is not None:
                if peer >= len(core) or not core[peer]:
                    return "outside"
            if contact >> 4 == 1:
                return tuple(sorted((home, peer)))
            if contact == 5:  # Both observers read one unit and their contact was quiet.
                home, limit = peer, depth
                break
        else:
            check(row[0] == 1, "Unformed carrier trace does not end at an initial one-load stock")
            return None


def scan(directory, receipt_path):
    receipt = json.loads(receipt_path.read_text())
    bounded = "buffered_owners" in receipt
    files = ["rows.u8", "neighbors.u32", "reverse.u8"]
    if bounded:
        pins = receipt["inputs_sha256"]
        n = receipt["buffered_owners"]
        files.extend(["core-mask.u8", "keys.u64"])
    else:
        source = receipt["native_input_provenance"]
        pins = {**source["geometry_sha256"], "rows.u8": source["rows_sha256"]}
        n = receipt["reporting_owners"]
    inputs = {}
    for name in files:
        with (directory / name).open("rb") as f:
            digest = file_digest(f, "sha256").hexdigest()
        check(digest == pins[name], "Wrong native input: " + name)
        inputs[name] = digest
    rows = np.memmap(directory / "rows.u8", dtype="u1", mode="r", shape=(n, 48))
    graph = np.memmap(directory / "neighbors.u32", dtype="<u4", mode="r", shape=(n, 3))
    reverse = np.memmap(directory / "reverse.u8", dtype="u1", mode="r", shape=(n, 3))
    core = keys = None
    excluded = Counter()
    if bounded:
        core = np.memmap(directory / "core-mask.u8", dtype="u1", mode="r", shape=(n,))
        keys = np.memmap(directory / "keys.u64", dtype="<u8", mode="r", shape=(n,))
        check(np.count_nonzero(core) == receipt["reporting_owners"], "Wrong certified population")
        check(np.all(keys[1:] > keys[:-1]), "Rows must be in increasing native address order")

    def address(local):
        if bounded:
            return str(int(receipt["key_offset_base"]) + int(keys[local]))
        return local
    all_thirds, followed, opposite_count = 0, 0, 0
    labels, joint, per_exposure = Counter(), Counter(), Counter()
    witnesses = {}
    readings = defaultdict(list)
    for start in range(0, n, 1 << 18):
        block = rows[start:start+(1<<18)]
        eligible = ((block[:,2] == 2) & (block[:,22] == 1) & (block[:,29] == 0)
                    & ((block[:,34] & 3) == (block[:,34] >> 2)))
        if bounded:
            eligible &= core[start:start+len(block)] != 0
        for home in map(int, start + np.flatnonzero(eligible)):
            row = rows[home]
            strict, route = int(row[3]), int(row[23])
            partner, receiver = int(graph[home, strict]), int(graph[home, route])
            if partner == receiver:
                continue
            if bounded and any(p >= n or not core[p] for p in (partner, receiver)):
                excluded["original_partner_or_receiver"] += 1
                continue
            all_thirds += 1
            birth = int(depths(row)[strict])
            later = [(depths(rows[o]) > birth) & (depths(rows[o]) != 65535) for o in (home, partner)]
            counts = [int(np.count_nonzero(mask)) for mask in later]
            if min(counts) == 0:
                continue
            if bounded and any(p >= n or not core[p] for o, mask in zip((home, partner), later)
                               for p in graph[o, mask]):
                excluded["later_contact_peer"] += 1
                continue
            followed += 1
            for owner, mask in zip((home, partner), later):
                r = rows[owner]
                check(all((int(r[4+s]) & 0xf3) == 1 for s in np.flatnonzero(mask)),
                      "Later free service did not read one unit")
            raw, corr = int(row[35]), int(row[36])
            expected_copy = 16 + 2*(raw & 1) + (corr & 1)
            back = int(reverse[home, route])
            check(graph[receiver, back] == home and rows[receiver, 37+back] == expected_copy,
                  "Active detector copy mismatch")
            check(rows[partner,45] == row[34] >> 2 and rows[partner,46] == (raw >> 1) + (corr & 2),
                  "Partner detector copy mismatch")
            opposite = (corr & 1) != (corr >> 1)
            opposite_count += int(opposite)
            readings[int(row[34] & 3), sum(counts)].append((corr & 1, corr >> 1))
            per_exposure[str(sum(counts))] += 1
            roots = stock_at_close(home, graph, rows, core), stock_at_close(partner, graph, rows, core)
            birth_pair = tuple(sorted((home, partner)))
            if "outside" in roots:
                excluded["quiet_swap_trace"] += 1
                continue
            if roots == (None, None):
                label = "two_initial_stocks"
            elif None in roots:
                label = "one_initial_stock_one_formed_half"
            elif roots[0] != roots[1]:
                label = "different_formed_pairs"
            elif roots[0] == birth_pair:
                label = "original_pair"
            else:
                label = "same_other_formed_pair"
            labels[label] += 1
            joint[label] += int(opposite)
            if label not in witnesses:
                witnesses[label] = {"source": address(home), "actual_partner": address(partner), "receiver": address(receiver),
                                    "later_primary_contacts": counts, "axis": int(row[34] & 3),
                                    "active_corrected_bit": corr & 1, "partner_corrected_bit": corr >> 1,
                                    "control_formation_origins": [None if r is None else [address(o) for o in r] for r in roots]}
    unrelated, controls = 0, 0
    for same_axis_and_contacts in readings.values():
        if len(same_axis_and_contacts) < 2:
            continue
        controls += len(same_axis_and_contacts)
        source_order = same_axis_and_contacts
        other_partners = source_order[1:] + source_order[:1]
        unrelated += sum(bits[0] != other[1] for bits, other in zip(source_order, other_partners))
    region = {"buffered_owners": n, "core_boundary_exclusions": dict(excluded)} if bounded else {}
    return {"release": receipt["release"], "level": receipt["level"], "seed": receipt["base_seed"],
            "owners": receipt["reporting_owners"], **region, "inputs_sha256": inputs, "idle_equal_axis_third_receipts": all_thirds,
            "with_later_primary_services_at_both_ends": followed,
            "opposite_partner_and_receiver_corrected_bits": opposite_count,
            "cyclically_reassigned_partner_comparisons": controls,
            "opposite_after_partner_reassignment": unrelated,
            "by_total_later_primary_services": dict(sorted(per_exposure.items())),
            "quiet_swap_control_origin_cohorts": dict(sorted(labels.items())),
            "observed_opposite_by_control_cohort": dict(sorted(joint.items())),
            "first_witness_per_control_cohort": witnesses}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("material_directory", type=Path)
    parser.add_argument("--input-receipt", type=Path, default=RUNS / "level10-observer0.json")
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    result = scan(args.material_directory, args.input_receipt)
    if args.verify:
        reference = "idle-pairs-202.json" if result["level"] == 202 else "idle-pairs.json"
        check(result == json.loads((HERE / reference).read_text()), "Receipt mismatch")
    else:
        print(json.dumps(result, indent=2))
