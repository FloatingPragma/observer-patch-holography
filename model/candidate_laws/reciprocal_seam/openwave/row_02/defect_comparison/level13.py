"""Read all completed Level 13 catalogue footprints from the signed seams and material shard."""
import argparse
import json
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np

from ....observer_tests.geometry.matched_material_disk import LARGE, read_shard
from .catalogue import catalogue_inputs, fetch_checked, seam_columns, sha256, write_board
from .formation_work import crosscheck_meter, formation_work, signed_work_panel


HERE = Path(__file__).resolve().parent
RESULT = HERE / "l13-summary.json"
CSV = HERE / "l13-work-entropy.csv.gz"
IDENTITY = HERE.parents[2].parent / "reciprocal_seam_history/coupled_v2/level13-material-identity.json"


def run(cache, destination):
    props, seam_path, hashes = catalogue_inputs(cache, "l13")
    identity = json.loads(IDENTITY.read_bytes())
    if not identity["passed"] or identity["owners_compared_exhaustively"] != 20 * 4**13:
        raise ValueError("Level 13 material identity failed")
    material_manifest = fetch_checked(cache / "manifest.json", LARGE + "manifest.json",
                                      identity["archived_manifest_sha256"])
    entry = json.loads(material_manifest.read_bytes())["shards"][0]
    material = fetch_checked(cache / Path(entry["path"]).name, LARGE + entry["path"], entry["sha256"])
    graph, rows = read_shard(material, entry)
    seams = seam_columns(seam_path)
    a, b = seams["first_offset"], seams["second_offset"]
    work = formation_work(rows, graph, a, seams["first_slot"], b, seams["second_slot"], seams["seam_sign"])
    name = "l13-receipts.csv.gz"
    delivery = json.loads((cache/"catalogue.json").read_bytes())["files"][name]
    receipts = fetch_checked(cache/name, delivery["url"], delivery["sha256"])
    signed = signed_work_panel(rows, graph, np.asarray, seams, work, receipts)
    if signed["all_linked_third_receipts"] != delivery["rows"]:
        raise ValueError("Incomplete third-receiver census")
    hashes[name] = delivery["sha256"]
    result = write_board("l13", props, seams, work, destination)
    result.update({
        "domain": "Reciprocal Seam v3, complete surface footprints in Level 13 archive shard zero with eight exterior rings trimmed.",
        "untrimmed_shard_owners": len(rows), "trimmed_reporting_owners": 1024144,
        "excluded_truncated_footprints": 177,
        "input_sha256": {**hashes, IDENTITY.name: sha256(IDENTITY),
                         "level13/manifest.json": identity["archived_manifest_sha256"],
                         entry["path"]: entry["sha256"]},
        "individual_reversible_weight_controls": crosscheck_meter(rows, graph, a, b, work),
        "receipt_work_by_sign": signed,
    })
    return result


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--cache", type=Path, required=True, help="Directory for authenticated archive inputs")
    p.add_argument("--verify", action="store_true")
    args = p.parse_args()
    if args.verify:
        with TemporaryDirectory() as tmp:
            receipt = run(args.cache, Path(tmp)/CSV.name)
        if json.loads(json.dumps(receipt)) != json.loads(RESULT.read_bytes()) or sha256(CSV) != receipt["sha256_of_per_footprint_csv_gz"]:
            raise SystemExit("The Level 13 work/entropy catalogue differs")
        print("Verified every complete Level 13 marked seam, component and joined table.")
    else:
        receipt = run(args.cache, CSV)
        RESULT.write_text(json.dumps(receipt, indent=2) + "\n")
        print(f"Recorded {receipt['footprints']} Level 13 footprints.")
