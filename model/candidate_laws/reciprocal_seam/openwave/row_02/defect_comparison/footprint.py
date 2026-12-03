"""Read the faces, repairs, third-party receipts and meter references of named catalogue entries."""
import argparse
import csv
import gzip
import json
from pathlib import Path

from .catalogue import catalogue_inputs, fetch_checked, sha256


HERE = Path(__file__).resolve().parent


def select(path, wanted, board=None):
    result = {key: [] for key in wanted}
    with gzip.open(path, "rt", newline="") as f:
        for row in csv.DictReader(f):
            key = int(row["component_id"])
            if key in wanted and (board is None or row["board"] == board):
                result[key].append(row)
    return result


def casebook(board, keys, cache):
    props, seams, hashes = catalogue_inputs(cache, board)
    name = board + "-receipts.csv.gz"
    entry = json.loads((cache / "catalogue.json").read_text())["files"][name]
    receipts = fetch_checked(cache / name, entry["url"], entry["sha256"])
    hashes[name] = entry["sha256"]
    work = HERE / (board + "-work-entropy.csv.gz")
    hashes[work.name] = sha256(work)
    summary = HERE / ("l13-summary.json" if board == "l13" else "l202-work-entropy.json")
    if hashes[work.name] != json.loads(summary.read_text())["sha256_of_per_footprint_csv_gz"]:
        raise ValueError("Work table differs from the verified native reconstruction")
    wanted = set(keys)
    index = HERE / "signed-shape-index.csv.gz"
    classes = json.loads((HERE / "signed-shapes.json").read_text())
    hashes[index.name] = sha256(index)
    if hashes[index.name] != classes["index_sha256"]:
        raise ValueError("Shape index differs from its registered class definitions")
    labels = select(index, wanted, board)
    features, markings, third, meters = (select(path, wanted) for path in (props, seams, receipts, work))
    cases = []
    for key in keys:
        if any(len(table[key]) != 1 for table in (features, meters, labels)):
            raise ValueError(f"Expected one complete {board} catalogue record for ID {key}")
        f, m = features[key][0], meters[key][0]
        marks = [{k: int(v) for k,v in s.items() if k != "component_id"} for s in markings[key]]
        face_sums = {}
        for s in marks:
            for side in ("left", "right"):
                fid, value = s[side+"_face_id"], s[side+"_curl"]
                if face_sums.setdefault(fid, value) != value:
                    raise ValueError("Two seams disagree about a shared face")
        if len(marks) != int(f["edges"]) or len(face_sums) != int(f["faces"]):
            raise ValueError("Incomplete face/seam join")
        deliveries = [{k: v if k in ("active_axis", "partner_axis") else int(v)
                       for k,v in rec.items() if k != "component_id"} for rec in third[key]]
        pairs = {tuple(sorted((s["first_offset"], s["second_offset"]))) for s in marks}
        if len(deliveries) != int(f["third_receipts"]) or any(
            tuple(sorted((rec["source_offset"], rec["partner_offset"]))) not in pairs for rec in deliveries
        ):
            raise ValueError("Third-observer record lacks its formation")
        cases.append({"component_id": key, "shape": f["shape"],
                      "signed_shape_class_id": int(labels[key][0]["signed_shape_class_id"]),
                      "faces": [{"face_id": i, "signed_boundary_sum": n} for i,n in sorted(face_sums.items())],
                      "enclosing_signed_seam_sum": sum(face_sums.values()),
                      "marked_seams": marks, "third_observer_records": deliveries,
                      "archived_weak_reading_group": f["group"],
                      "replica_work_in_gaps": {"site": int(m["site_work_gaps"]),
                                               "bond": int(m["bond_work_half_gaps"])/2},
                      "entropy_nats": {"sampled_endpoint_after_minus_before": float(m["endpoint_load_entropy_change_nats"]),
                                       "ordered_seam_after_minus_before": float(m["ordered_seam_load_entropy_change_nats"]),
                                       "empirical_weak_Z_signs": float(m["empirical_signed_entropy_nats"])
                                         if m["empirical_signed_entropy_nats"] else None},
                      "matched_charge_meter": {t: {"mean_in_code_charge_units": float(f["meter_"+t+"_Q"]),
                          "interval_95": [float(f["meter_"+t+"_95_low"]), float(f["meter_"+t+"_95_high"])]}
                          for t in ("lower", "upper") if f["meter_"+t+"_Q"]},
                      "bulk_rest_energy": None})
    return {"board": board, "native_addresses": "Offsets in this board's published address convention",
            "source_sha256": hashes, "footprints": cases}


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("board", choices=("l13", "l202"))
    cli.add_argument("component_ids", type=int, nargs="+")
    cli.add_argument("--cache", type=Path, required=True)
    args = cli.parse_args()
    print(json.dumps(casebook(args.board, args.component_ids, args.cache), indent=2, allow_nan=False))
