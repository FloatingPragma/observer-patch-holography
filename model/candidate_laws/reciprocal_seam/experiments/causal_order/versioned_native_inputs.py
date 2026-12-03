"""Validate a fork and join's three input interventions on the released level-2 kernel.

Usage: python versioned_native_inputs.py ROOT LEFT RIGHT --output RECEIPT [--table TABLE]
Each input is a native owner's sharp home load on its first mutually enrolled
seam. A home with no enrolled seam contributes its sealed preparation alone.


Historical replay of the registered December 1 preparation. Its material detector and archive identifiers belong to that acquisition.
"""

import argparse
import gzip
from hashlib import sha256
import json
from pathlib import Path
import sys
from tempfile import TemporaryDirectory

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[4]))
from model.candidate_laws.reciprocal_seam.experiments.neutral_current.native_preparation import (
    NativePreparation, TABLE_HASH, build_table,
)


def first_payloads(rows, runner, archived=None):
    """Recover each input from both endpoint receipts and check the initiating seal."""
    payloads = []
    for owner, row in enumerate(rows):
        enrolled = []
        for slot, raw_peer in enumerate(runner.graph[owner]):
            peer = int(raw_peer)
            back = int(runner.reverse[owner, slot])
            left = int(row[4 + slot])
            right = int(rows[peer, 4 + back])
            depth = int.from_bytes(row[8 + 2*slot:10 + 2*slot].tobytes(), "little")
            peer_depth = int.from_bytes(rows[peer, 8 + 2*back:10 + 2*back].tobytes(), "little")
            mutual = (int(row[7]) >> slot) & (int(rows[peer, 7]) >> back) & 1
            if (runner.graph[peer, back] != owner or depth != peer_depth
                    or (left >> 4) != (right >> 4)
                    or bool(mutual) != bool(depth) or bool(mutual) == ((left >> 4) == 3)):
                raise ValueError("Incompatible reciprocal appointment record")
            if mutual:
                if (left & 3) != (right >> 2 & 3) or (left >> 2 & 3) != (right & 3):
                    raise ValueError("Endpoints disagree on measured load")
                enrolled.append((depth, slot, peer, left, right))
        if len({item[0] for item in enrolled}) != len(enrolled):
            raise ValueError("Conflicting appointments tied at an endpoint")
        if enrolled:
            depth, slot, peer, left, right = min(enrolled)
            value = left & 3
            if value != row[0]:
                raise ValueError("First enrolled comparison did not read the sealed home load")
            name = f"s/{min(owner, peer)}/{max(owner, peer)}"
            if archived:
                entry = archived[name]
                if (entry["book_depth"] != depth or entry["reads"][f"home/{owner}"] != [f"p/{owner}", value]):
                    raise ValueError("Comparison differs from archived writer and reading")
            payloads.append({"owner": owner, "value": value, "seam": name, "peer": peer, "slot": slot,
                             "book_depth": depth, "owner_receipt_byte": left, "peer_receipt_byte": right})
        else:
            payloads.append({"owner": owner, "value": int(row[0]), "seam": None})
        if archived and archived[f"p/{owner}"]["writes"][f"home/{owner}"] != payloads[-1]["value"]:
            raise ValueError("Initial preparation differs from archived input")
    return payloads


def run_native_inputs(origins, table_path=None):
    if len(origins) != 3 or len(set(origins)) != 3 or any(not 0 <= site < 320 for site in origins):
        raise ValueError("Supply three distinct native level-2 observer IDs in 0..319")
    archive = gzip.decompress((HERE / "primary_orders.json.gz").read_bytes())
    audit = json.loads((HERE / "audit.json").read_text())
    if sha256(archive).hexdigest() != audit["uncompressed_graph_sha256"]:
        raise ValueError("Archived primary comparison graph digest differs")
    label = "source_2_0"
    events = json.loads(archive)[label]["events"]
    with TemporaryDirectory(prefix="rs-versioned-inputs-") as temp:
        scratch = Path(temp)
        table = Path(table_path).resolve() if table_path else build_table(scratch)
        runner = NativePreparation(scratch, table, level=2, release="20261201-coupled-v2")
        if runner.kernel_hash != audit["kernel_sha256"]:
            raise ValueError("Source kernel differs from registered causal census")
        base_settings = {8: (2, -1, -1, -1), 20: (0, -1, -1, -1)}
        base = runner.run(base_settings)
        base_hash = sha256(base.tobytes()).hexdigest()
        if base_hash != audit["arms"][label]["row_sha256"]:
            raise ValueError("Baseline native preparation differs from archived arm")
        first = first_payloads(base, runner, events)
        baseline_values = bytes(p["value"] for p in first)
        arms = []
        for site in origins:
            altered = (first[site]["value"] + 1) % 3
            changed = runner.run({**base_settings, site: (altered, -1, -1, -1)})
            if not np.array_equal(changed[:, 7:22], base[:, 7:22]):
                raise ValueError("Enrollment, ballot or service priority changed")
            if np.flatnonzero(changed[:, 0] != base[:, 0]).tolist() != [site]:
                raise ValueError("Intervention changed another sealed home")
            checked = first_payloads(changed, runner)
            difference = [p["owner"] for p, q in zip(first, checked, strict=True) if p["value"] != q["value"]]
            if (difference != [site] or checked[site]["value"] != altered
                    or first[site]["seam"] is None or first[site]["seam"] != checked[site]["seam"]):
                raise ValueError("Failed to isolate the shared input intervention")
            arms.append({"origin": site, "original_first_record": first[site],
                         "altered_first_record": checked[site], "changed_input_owners": difference,
                         "full_rows_sha256": sha256(changed.tobytes()).hexdigest(),
                         "payloads_sha256": sha256(bytes(p["value"] for p in checked)).hexdigest()})
    return {"release": "20261201-coupled-v2", "sphere_level": 2, "native_owners": 320, "arm": label,
            "input_menu": "Sharp own home as read by both endpoints of the first mutually enrolled seam. Isolated homes use their own seal.",
            "source_owner_order": list(origins), "untreated_pilot_sha256": runner.untreated_hash,
            "native_kernel_sha256": runner.kernel_hash, "detector_table_sha256": TABLE_HASH,
            "archive_parent_graph_sha256": audit["uncompressed_graph_sha256"],
            "baseline_full_rows_sha256": base_hash, "baseline_payloads_sha256": sha256(baseline_values).hexdigest(),
            "owners_with_a_peer_read": sum(p["seam"] is not None for p in first),
            "native_enrollment_ballots_and_book_depths_identical_in_all_arms": True, "interventions": arms}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("origins", nargs=3, type=int)
    parser.add_argument("--table", type=Path)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    args.output.write_text(json.dumps(run_native_inputs(args.origins, args.table), indent=2) + "\n")
