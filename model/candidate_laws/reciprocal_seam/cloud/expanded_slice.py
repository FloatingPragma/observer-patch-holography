"""Certify the larger Level 202 preparation against the earlier central observer."""
import argparse
import json
from pathlib import Path

import numpy as np

from model.candidate_laws.reciprocal_seam.level202_observer import HASHES, file_hash, replay


def columns(path):
    with np.load(path, allow_pickle=False) as packed:
        return (np.cumsum(packed["offset_delta"], dtype="<u8"),
                np.cumsum(packed["version_delta"], dtype="<i4"), packed["port_and_load"])


def run(directory, reference, output, *, release=None):
    old = json.loads(reference.read_text())
    geo = json.loads((directory / "geometry.json").read_text())
    primary = json.loads((directory / "summary.json").read_text())
    boundary = json.loads((directory / "boundary.json").read_text())
    if (geo["center"] != old["observer_native_address"] or geo["address_base"] != old["key_offset_base"]
            or geo["core_radius"] <= old["last_exact_version"] or geo["level"] != 202
            or primary["seed"] != old["base_seed"] or not primary["all_core_dependencies_certified"]
            or boundary["seed"] != primary["seed"] or not boundary["core_certified"]
            or boundary["core_owners"] != geo["core"] or boundary["geometry_owners"] != geo["owners"]):
        raise ValueError("Expanded slice lacks matching native address, seed or complete boundary certificate")
    baseline = reference.parent / old["journal"]
    if file_hash(baseline) != old["journal_file_sha256"]:
        raise ValueError("Registered central journal changed")
    hashes = {f: file_hash(directory / f) for f in HASHES}
    options = {"release": release, "base_release": release} if release else {}
    result = replay(directory, output, input_hashes=hashes, **options)
    original, extended = columns(baseline), columns(output / result["journal"])
    keep = extended[1] <= old["last_exact_version"]
    if (result["last_exact_version"] <= old["last_exact_version"]
            or old["supplier_offsets_by_native_slot"] != result["supplier_offsets_by_native_slot"]
            or not all(np.array_equal(a, b[keep]) for a, b in zip(original, extended, strict=True))):
        raise ValueError("Earlier certified readings changed on enlargement of the same preparation")
    result["nested_control"] = {"previous_prefix_sha256": old["journal_file_sha256"],
                                "unchanged_through_version": old["last_exact_version"],
                                "matched_origin_value_version_and_slot": old["origin_count"]}
    result["core_radius"] = geo["core_radius"]
    result["halo_rings"] = geo["halo_rings"]
    result["material_boundary"] = boundary
    (output / "level202-central.json").write_text(json.dumps(result, indent=2) + "\n")
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("reference", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    result = run(args.directory, args.reference, args.output)
    print(result["origin_count"], result["last_exact_version"], result["nested_control"], flush=True)
