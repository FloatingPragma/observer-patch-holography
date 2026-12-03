"""Reproduce the pre-electric radius-3000 footprint comparison on its original archived material and receiver receipt."""
import argparse
import json
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np

from .catalogue import CATALOGUE_SHA, ROOT, catalogue_inputs, fetch_checked, seam_columns, sha256, write_board
from model.candidate_laws.reciprocal_seam_history.source import archived_run_bytes, RUN_HASHES
from .formation_work import crosscheck_meter, formation_work, require, signed_work_panel


HERE = Path(__file__).resolve().parent
RECEIPT = "level202-r3000/level202-central.json"
CERTIFICATE_SHA = RUN_HASHES[RECEIPT]


def original_certificate():
    return json.loads(archived_run_bytes(RECEIPT))
MATERIAL = ROOT + "20261201-versioned-v3/observations/supplementary/level202-r3000/material/"
OUTPUT = "l202-work-entropy.csv.gz"
SUMMARY = "l202-work-entropy.json"


def measure(cache, dest):
    properties, seam_file, digests = catalogue_inputs(cache, "l202")
    catalogue = json.loads((cache / "catalogue.json").read_bytes())
    certificate = original_certificate()
    dimensions = {"keys.u64": ("<u8", 1), "rows.u8": ("u1", 48),
                  "neighbors.u32": ("<u4", 3), "core-mask.u8": ("u1", 1)}
    arrays = {}
    n = certificate["buffered_owners"]
    for name, (dtype, width) in dimensions.items():
        digest = certificate["inputs_sha256"][name]
        require(digest == catalogue["native_input_hashes"]["l202"][name], "Catalogue material hash differs")
        path = fetch_checked(cache / name, MATERIAL+name, digest)
        digests[name] = digest
        shape = (n, width) if width > 1 else (n,)
        arrays[name] = np.memmap(path, mode="r", dtype=dtype, shape=shape)
    keys, rows, graph, core = (arrays[name] for name in dimensions)
    def lookup(offset):
        offset = np.asarray(offset, dtype=np.uint64)
        pos = np.searchsorted(keys, offset)
        require((pos < n).all() and np.array_equal(keys[pos], offset) and np.all(core[pos] == 1),
                "Catalogue address outside the enrolled reporting core")
        return pos

    seams = seam_columns(seam_file)
    a, b = (lookup(seams[side+"_offset"]) for side in ("first", "second"))
    gains = formation_work(rows, graph, a, seams["first_slot"], b, seams["second_slot"], seams["seam_sign"])
    meter = crosscheck_meter(rows, graph, a, b, gains)
    recv = catalogue["files"]["l202-receipts.csv.gz"]
    receipt_path = fetch_checked(cache / "l202-receipts.csv.gz", recv["url"], recv["sha256"])
    signed = signed_work_panel(rows, graph, lookup, seams, gains, receipt_path)
    require(signed["all_linked_third_receipts"] == recv["rows"] and signed["active_Z_receipts"] == 24700,
            "Missing third-receiver reports")
    summary = write_board("l202", properties, seams, gains, dest/OUTPUT)
    digests.update({"l202-receipts.csv.gz": recv["sha256"], "level202-central.json": CERTIFICATE_SHA})
    census = fetch_checked(cache / "signed-seam-census.json", catalogue["published_signed_seam_census"],
                           catalogue["published_signed_seam_census_sha256"])
    coverage = json.loads(census.read_bytes())["areas"]["l202"]
    require(coverage["closed_support_components"] == summary["footprints"], "Census scope differs")
    digests[census.name] = sha256(census)
    require(int(core.sum()) == 13504501, "Unexpected reporting core")
    return {**summary, "level": 202, "reporting_core_owners": 13504501, "core_radius_hops": 3000,
            "halo_rings": 96, "buffered_owners": n,
            "boundary_truncated_excluded": coverage["boundary_truncated_support_components"],
            "catalogue_hash": CATALOGUE_SHA, "verified_inputs_sha256": digests,
            "scalar_reversible_weight_controls": meter, "receipt_work_by_sign": signed,
            "scope": "Complete published shape components on the radius-3000 core of the archived slice. "
                     "Site and bond weights are separate added reversible apparatus assignments. Each "
                     "stroke is assayed independently against its own pre-service external stocks. "
                     "The CSV aggregates these strokes within each footprint. The load entropy draws "
                     "sample archived site or seam records. Rest-energy and matched regional vacuum "
                     "entropy have no measured value on this archive."}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cache", type=Path, required=True,
                        help="Directory for checksum-verified released inputs (about 1 GB)")
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    with TemporaryDirectory() as scratch:
        target = Path(scratch) if args.verify else HERE
        summary = measure(args.cache, target)
        raw = json.dumps(summary, indent=2, allow_nan=False) + "\n"
        if args.verify:
            if raw != (HERE/SUMMARY).read_text() or sha256(HERE/OUTPUT) != summary["sha256_of_per_footprint_csv_gz"]:
                raise ValueError("Level 202 catalogue differs from the deposited results")
            print("Verified all 528,330 footprint records, signed deliveries and reversible weight controls.")
        else:
            (target/SUMMARY).write_text(raw)
            print(summary["stroke_count_by_bond_half_gaps"], summary["receipt_work_by_sign"])
