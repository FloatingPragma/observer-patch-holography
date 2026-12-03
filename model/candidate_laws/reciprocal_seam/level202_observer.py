"""Generate the boundary-certified central history from the registered electric release."""
import argparse
from collections import deque
import gzip
from hashlib import file_digest, sha256
import json
from pathlib import Path
import struct
import subprocess
import sys
from tempfile import TemporaryDirectory
from time import monotonic

import numpy as np

HERE = Path(__file__).resolve().parent
RER = HERE.parents[2]
sys.path.insert(0, str(RER))
from model.candidate_laws.reciprocal_seam.experiments.causal_order.level202_primary import HASHES
from model.candidate_laws.reciprocal_seam.experiments.causal_order.versioned_repair import indices, read, run

from model.candidate_laws.reciprocal_seam import RELEASE

FIELDS = np.dtype([("key", "<u8"), ("version", "<u4"), ("load", "u1"), ("port", "u1")])



def file_hash(path):
    with path.open("rb") as stream:
        return file_digest(stream, "sha256").hexdigest()


def check_local_dispatch(folder, geo, rows, radius, *, implicit_addresses=False):
    graph = np.memmap(folder/"neighbors.u32", dtype="<u4", mode="r", shape=(geo["owners"], 3))
    depths = np.memmap(folder/"rows.u8", dtype="u1", mode="r", shape=(geo["owners"], 48))
    keys = (range(geo["owners"]) if implicit_addresses else
            np.memmap(folder/"keys.u64", dtype="<u8", mode="r", shape=(geo["owners"],)))
    root = geo["center_index"]
    queue = deque([(root, 0)])
    included = {root}
    while queue:
        i, d = queue.popleft()
        if d == radius:
            continue
        for s, j in enumerate(graph[i]):
            if depths[i, 4+s] >> 4 in (0, 1) and int(j) not in included:
                included.add(int(j))
                queue.append((int(j), d+1))
    owners = sorted(included)
    local = {a: i for i, a in enumerate(owners)}
    ports = [[(s, local[int(j)]) for s, j in enumerate(graph[i])
              if depths[i, 4+s] >> 4 in (0, 1) and int(j) in local] for i in owners]
    loads = [int(depths[i, 0]) for i in owners]
    prefix = rows[rows["version"] <= radius]
    expected = {int(row["key"]): (int(row["version"]), int(row["port"]), int(row["load"])) for row in prefix}
    seals = []
    for order in ("ascending", "descending"):
        histories, _, dispatch = run(ports, loads, order)
        recovered = {int(keys[root]): (0, 3, loads[local[root]])}
        for r, version in enumerate(histories[local[root]][1:radius+1], start=1):
            for slot, _, parent, fresh in version.deliveries:
                if parent != r-1:
                    raise ValueError("Dispatch cited the wrong previous version")
                for origin in indices(fresh):
                    recovered[int(keys[owners[origin]])] = r, slot, read(version, origin)
        if recovered != expected:
            raise ValueError("Local asynchronous dispatch disagrees with the streamed prefix")
        seals.append(dispatch)
    return {"last_checked_version": radius, "origins_compared": len(expected),
            "orders": ["ascending", "descending"], "dispatch_sha256": seals}


def write_pack(path, origins):
    # Keys increase in native address order. Separate delta columns compress
    # spatially adjacent addresses and versions without discarding any origin.
    keys, versions = origins["key"], origins["version"].astype("i4")
    key_delta = np.diff(keys, prepend=np.uint64(0))
    version_delta = np.diff(versions, prepend=np.int32(0))
    np.savez_compressed(path, offset_delta=key_delta, version_delta=version_delta,
                        port_and_load=origins["port"]*4 + origins["load"])
    with np.load(path) as data:
        if not (np.array_equal(np.cumsum(data["offset_delta"], dtype="<u8"), keys)
                and np.array_equal(np.cumsum(data["version_delta"], dtype="<i4"), versions)
                and np.array_equal(data["port_and_load"] // 4, origins["port"])
                and np.array_equal(data["port_and_load"] % 4, origins["load"])):
            raise ValueError("Packed central journal differs from simulated records")


def replay(folder, output, *, input_hashes=None, release=RELEASE, base_release=RELEASE):
    if release != RELEASE or base_release != RELEASE:
        raise ValueError("An earlier journal needs its explicitly pinned historical producer")
    if input_hashes is None:
        geo = json.loads((folder / "geometry.json").read_bytes())
        candidates = (HERE / "runs/level202-central.json", HERE / "runs/level202-r3000/level202-central.json")
        expected = [json.loads(path.read_bytes()) for path in candidates]
        selected = [run for run in expected if run["release"] == RELEASE and run["buffered_owners"] == geo["owners"]
                    and run["reporting_owners"] == geo["core"] and run["observer_native_address"] == str(geo["center"])]
        if len(selected) != 1:
            raise ValueError("The buffered geometry does not identify one current deposited Level 202 run")
        verified_inputs = selected[0]["inputs_sha256"]
    else:
        verified_inputs = input_hashes
    if set(verified_inputs) != set(HASHES):
        raise ValueError("Incomplete buffered material or geometry fingerprint")
    for name, expected in verified_inputs.items():
        if file_hash(folder/name) != expected:
            raise ValueError(f"Input digest mismatch: {name}")
    geo = json.loads((folder/"geometry.json").read_text())
    output.mkdir(parents=True, exist_ok=True)
    stem = "level202-central"
    with TemporaryDirectory(prefix="rs-v3-level202-") as scratch:
        temp = Path(scratch)
        executable = temp/"central"
        subprocess.run(["c++", "-O3", "-std=c++17", HERE/"level202_observer.cpp", "-o", executable], check=True)
        start = monotonic()
        prod = subprocess.run([executable, folder, str(geo["owners"]), str(geo["center_index"]), temp],
                              check=True, capture_output=True, text=True)
        elapsed = monotonic()-start
        summary = json.loads(prod.stdout)
        records = np.memmap(temp/"origins.bin", mode="r", dtype=FIELDS)
        if (len(records) != summary["origin_count"] or np.any(records["key"][1:] <= records["key"][:-1])
                or np.count_nonzero(records["port"] == 3) != 1):
            raise ValueError("Invalid addressed origin inventory")
        length = summary["last_exact_version"]
        counts = np.bincount(records["version"], minlength=length+1)
        if (len(counts) != length+1 or counts[0] != 1 or np.any(counts == 0)
                or (summary["first_halo_version"] is not None and summary["first_halo_version"] != length+1)):
            raise ValueError("Incomplete contiguous sequence of productive updates")
        dispatch = check_local_dispatch(folder, geo, records, min(12, length))
        route = (temp/"route.txt").read_bytes()
        chain = [[int(s) for s in line.split()] for line in route.splitlines()]
        previous = int(geo["center"]) - int(geo["address_base"])
        for i, (receiver, version, port, sender) in enumerate(chain):
            if receiver != previous or version != length-i or port not in (0, 1, 2):
                raise ValueError("Incomplete provenance route")
            previous = sender
        if len(chain) != length or previous != summary["deepest_origin_key_offset"]:
            raise ValueError("Provenance route did not reach the measured origin")
        pack = output/(stem+"-journal.npz")
        trace = output/(stem+"-route.txt.gz")
        write_pack(pack, records)
        trace.write_bytes(gzip.compress(route, mtime=0))
        summary.update({
            "release": release, "base_release": base_release,
            "base_seed": json.loads((folder/"summary.json").read_text())["seed"],
            "level": 202, "observer_native_address": geo["center"], "key_offset_base": geo["address_base"],
            "buffered_owners": geo["owners"], "reporting_owners": geo["core"], "inputs_sha256": verified_inputs,
            "method": "Exact single-observer evaluation of v3 previous-version repair using enrolled distances. Each origin's earliest shared material reading is checked at both endpoints. For each incoming origin, the lowest native slot reaching it at the previous version is selected. The exported route applies this tie rule independently at every receiving observer.",
            "closure_certified": summary["first_halo_version"] is None,
            "scope": "Native core readings only, up to but excluding the first reachable halo owner. Every path of this length stays within certified core records. Further unobserved arrivals can enlarge the component. A prefix ending at the core boundary has no closure seal.",
            "journal": pack.name, "route": trace.name, "journal_file_bytes": pack.stat().st_size,
            "raw_origin_rows_sha256": file_hash(temp/"origins.bin"),
            "journal_file_sha256": file_hash(pack), "route_file_sha256": file_hash(trace),
            "journal_codec": "NPZ arrays in ascending native key order. Cumulative offset_delta plus key_offset_base gives each native origin. Cumulative version_delta gives its first arrival version. port_and_load divmod 4 gives ingress slot and measured load. Slot 3 is the local origin. Supplier version is arrival version minus one for each nonlocal origin.",
            "route_columns": ["receiving_key_offset", "receiving_version", "receiving_native_slot", "supplying_key_offset"],
            "load_counts": np.bincount(records["load"], minlength=3).tolist(),
            "ingress_counts_slots_0_1_2_self": np.bincount(records["port"], minlength=4).tolist(),
            "asynchronous_control": dispatch, "central_kernel_elapsed_seconds": round(elapsed, 3),
        })
        (output/(stem+".json")).write_text(json.dumps(summary, indent=2)+"\n")
    return summary


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("buffered_replay", type=Path)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    receipt = replay(args.buffered_replay, args.output)
    print(f"Level 202 central history: {receipt['last_exact_version']} updates and {receipt['origin_count']} origins")
