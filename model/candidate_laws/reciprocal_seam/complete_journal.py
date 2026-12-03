"""Recover and certify a versioned journal from a complete native electric sphere.

First run reciprocal_seam.large_geometry and reciprocal_seam.large_native_primary in the same directory.
The selected observer calculation uses linear storage. Its component census
also counts the origin memberships implied at closure throughout the sphere.
"""
import argparse
import gzip
import json
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory
from time import monotonic

import numpy as np

from .coupled.coupled_decode import decode_record
from .coupled.native import KERNEL_HASH, BOUNDARY_HASH
from .experiments.neutral_current.native_preparation import TABLE_HASH
from . import RELEASE
from .level202_observer import FIELDS, check_local_dispatch, file_hash, write_pack


HERE = Path(__file__).resolve().parent
SOURCE = HERE / "level202_observer.cpp"


def base_records(directory):
    base = json.loads((directory/"base_provenance.json").read_text())
    geometry = json.loads((directory/"geometry.json").read_text())
    n = 20 * 4**base["level"]
    if (base["kernel_sha256"] != KERNEL_HASH or base["boundary_header_sha256"] != BOUNDARY_HASH
            or base["table_sha256"] != TABLE_HASH or n != base["owners"] or n != geometry["owners"]
            or base["geometry_sha256"] != geometry["geometry_sha256"]):
        raise ValueError("Unexpected complete-sphere preparation")
    electric = json.loads((directory/"electric-summary.json").read_bytes())
    if (base["release"] != RELEASE or electric["release"] != RELEASE or electric["owners"] != n
            or electric["electric_sha256"] != base["electric_sha256"] or electric["input_sha256"]["rows.u8"] != base["rows_sha256"]):
        raise ValueError("Electric archive does not identify the complete material preparation")
    digests = {"electric.i8": base["electric_sha256"], **base["geometry_sha256"], "rows.u8": base["rows_sha256"], "summary.json": base["summary_sha256"]}
    for name, expected in digests.items():
        if file_hash(directory/name) != expected:
            raise ValueError(f"Changed preparation input: {name}")
    return base, geometry, json.loads((directory/"summary.json").read_text())


def package(directory, output, work, owner, stats, seconds):
    base, geometry, primary = base_records(directory)
    n = base["owners"]
    graph = np.memmap(directory/"neighbors.u32", dtype="<u4", mode="r", shape=(n, 3))
    rows = np.memmap(directory/"rows.u8", dtype="u1", mode="r", shape=(n, 48))
    records = np.memmap(work/"origins.bin", dtype=FIELDS, mode="r")
    length = stats["last_exact_version"]
    counts = np.bincount(records["version"], minlength=length+1)
    if (stats["first_halo_version"] is not None or len(counts) != length+1 or np.any(counts == 0)
            or counts[0] != 1 or len(records) != stats["origin_count"]):
        raise ValueError("Incomplete selected journal on closed sphere")
    for start in range(0, len(records), 200000):
        batch = records[start:start+200000]
        keys = batch["key"]
        if (keys[-1]>=n or np.any(keys[1:]<=keys[:-1]) or (start and keys[0]<=records["key"][start-1])
                or np.any(batch["load"] != rows[keys, 0]) or np.any(batch["port"]>3)
                or np.any((batch["port"] == 3) != (keys == owner))
                or np.any((keys == owner) != (batch["version"] == 0))):
            raise ValueError("Invalid or duplicated sharp origin record")
    census = stats["complete_graph_census"]
    sizes = census["size_multiplicities"]
    if (census["owners"] != n or sum(k*v for k,v in sizes) != n
            or sum(k*k*v for k,v in sizes) != census["implied_origin_memberships"]
            or stats["origin_count"] not in [k for k,_ in sizes]
            or census["enrolled_seams"] != primary["strict_all_owners"]+primary["quiet_all_owners"]):
        raise ValueError("Invalid enrolled component census")
    control = check_local_dispatch(directory, {"owners": n, "center_index": owner}, records, min(length, 12),
                                   implicit_addresses=True)
    trace = (work/"route.txt").read_bytes()
    steps = [tuple(map(int, line.split())) for line in trace.splitlines()]
    previous = owner
    for i,(a, version, slot, b) in enumerate(steps):
        if a != previous or graph[a, slot] != b or rows[a, 4+slot] >> 4 not in (0, 1) or version != length-i:
            raise ValueError("Supplier witness fails native port, grant or version check")
        previous = b
    if (len(steps) != length or previous != stats["deepest_origin_key_offset"]
            or stats["direct_signal_replay"]["matched_handoffs_in_each_order"] != length):
        raise ValueError("Incomplete measured supplier chain")

    output.mkdir(parents=True, exist_ok=True)
    stem = f"level{base['level']}-observer{owner}"
    journal = output/f"{stem}-journal.npz"
    route = output/f"{stem}-route.txt.gz"
    write_pack(journal, records)
    route.write_bytes(gzip.compress(trace, mtime=0))

    schema = json.loads((HERE/"coupled/row_schema.json").read_text())
    other = next((i for i,row in enumerate(rows) if row[22] == 1), None)
    def terminal(i):
        return decode_record(rows[i].tobytes(), schema=schema, round_cut=2)["terminal"]
    clock = {"selected_owner_native_terminal": terminal(owner), "v3_updates_with_paired_clock_sample": 0,
             "sphere_native_terminal_acquisitions": primary["core_probe_status_counts"][1],
             "positive_control_selection": "Lowest native ID with an acquired terminal appointment",
             "positive_control_owner": other,
             "positive_control_terminal": terminal(other) if other is not None else None,
             "clock_relation": "The two booked material exposures use the independent spatial hand in the electric release. Journal updates and closure seals have no paired material-clock sample."}
    peak = 1 + int(np.argmax(counts[1:])) if length else None
    stats.update({
        "release": RELEASE, "base_release": base["release"], "level": base["level"], "base_seed": base["seed"],
        "key_offset_base": "0", "observer_native_address": str(owner), "reporting_owners": n,
        "closure_certified": True, "seal_version": length+1, "remote_origin_readings": len(records)-1,
        "snapshots_including_home_and_seal": length+2, "productive_commits": length, "closure_commits": 1,
        "origins_per_update": {"first_update": int(counts[1]) if length else 0,
                               "peak_count": int(counts[peak]) if length else 0,
                               "first_peak_version": peak if length else None,
                               "last_productive_count": int(counts[-1]) if length else 0},
        "clock_readout": clock,
        "native_input_provenance": base, "native_geometry": geometry,
        "native_primary_seams": {kind: primary[kind+"_all_owners"] for kind in ("strict","quiet","abstained")},
        "load_counts": np.bincount(records["load"], minlength=3).tolist(),
        "ingress_counts_slots_0_1_2_self": np.bincount(records["port"], minlength=4).tolist(),
        "asynchronous_control": control, "selected_kernel_elapsed_seconds": round(seconds, 3),
        "selected_kernel_sha256": file_hash(SOURCE), "journal": journal.name,
        "journal_file_sha256": file_hash(journal), "journal_file_bytes": journal.stat().st_size,
        "raw_origin_rows_sha256": file_hash(work/"origins.bin"), "route": route.name,
        "route_file_sha256": file_hash(route),
        "route_columns": ["receiving_key_offset", "receiving_version", "receiving_native_slot", "supplying_key_offset"],
        "scope": "Complete material preparation and full enrolled-component census. The selected observer's entire journal is evaluated by the proved first-arrival relation. Opposite local dispatches check its first versions and independent forward replays of its farthest tag check all links to that origin. Membership totals across components follow from the finite consensus theorem.",
    })
    (output/f"{stem}.json").write_text(json.dumps(stats, indent=2)+"\n")
    return stats


def replay(directory, output, owner):
    base = json.loads((directory/"base_provenance.json").read_text())
    if not 0 <= owner < base["owners"]:
        raise ValueError("Observer is outside the complete sphere")
    with TemporaryDirectory(prefix="rs-closed-sphere-") as temp:
        work = Path(temp)
        binary = work/"selected"
        subprocess.run(["c++", "-O3", "-std=c++17", SOURCE, "-o", binary], check=True)
        start = monotonic()
        result = subprocess.run([binary, directory, str(base["owners"]), str(owner), work, "--complete"],
                                check=True, capture_output=True, text=True)
        return package(directory, output, work, owner, json.loads(result.stdout), monotonic()-start)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("--owner", type=int, default=0)
    parser.add_argument("--output", type=Path, default=HERE/"runs")
    args = parser.parse_args()
    result = replay(args.directory, args.output, args.owner)
    print(f"Observer {args.owner}: {result['remote_origin_readings']} remote readings, seal {result['seal_version']}")
