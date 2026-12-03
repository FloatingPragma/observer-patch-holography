"""Execute and verify two local journal comparisons for every Level 10 observer."""
from argparse import ArgumentParser
from collections import Counter
from hashlib import file_digest
import json
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory
from time import monotonic

import numpy as np

from .runs.read_selected import lookup


HERE = Path(__file__).resolve().parent


def digest(file):
    with file.open("rb") as stream:
        return file_digest(stream, "sha256").hexdigest()


def execute(kernel, folder, n, select, temp):
    records_path = temp/"prefix.txt"
    start = monotonic()
    binary = subprocess.run([kernel, folder, str(n), select, records_path],
                            capture_output=True, text=True, check=True)
    counts = json.loads(binary.stdout)
    records = {}
    for line in records_path.read_text().splitlines():
        owner, version, size, *words = map(int, line.split())
        if len(words) != 3*size or (owner, version) in records:
            raise ValueError("Incomplete or duplicate prefix export")
        records[owner, version] = sorted(zip(words[::3], words[1::3], words[2::3], strict=True))
    return counts, records, round(monotonic()-start, 3)


def check_small_control(kernel, temp):
    archive = HERE/"runs/level2-seed2026120113.npz"
    manifest = json.loads((HERE/"runs/manifest.json").read_text())
    source = next(row for row in manifest["runs"] if row["level"] == 2)
    if digest(archive) != source["archive_sha256"]:
        raise ValueError("Reference input checksum differs")
    with np.load(archive) as data:
        graph, rows, packed = data["neighbors"], data["primary_rows"], data["first_receipts"]
        graph.tofile(temp/"neighbors.u32")
        data["reverse"].tofile(temp/"reverse.u8")
        rows.tofile(temp/"rows.u8")
    n = len(graph)
    counts, records, elapsed = execute(kernel, temp, n, "all", temp)
    valid = packed != 65535
    versions = packed >> 4
    levels = np.max(np.where(valid, versions, 0), axis=1)
    for r, label in [(1, "version_one"), (2, "version_two")]:
        histogram, values = Counter(), Counter()
        joint = exclusive = 0
        for i in range(n):
            if levels[i]+1 < r:
                if (i, r) in records:
                    raise ValueError("A sealed observer wrote another record")
                continue
            new = np.flatnonzero(valid[i] & (versions[i] == r))
            facts = [(int(j), int(packed[i,j]>>2 & 3), int(packed[i,j]&3)) for j in new]
            if records[i,r] != facts:
                raise ValueError(f"Different archived local journal at observer {i}, version {r}")
            histogram[len(facts)] += 1
            values.update(v for _, v, _ in facts)
            joint += len({s for _, _, s in facts}) > 1
            exclusive_ports = set()
            for origin, _, chosen in facts:
                available = [s for s, peer in enumerate(graph[i])
                             if valid[i,peer] and versions[i,peer] == 1
                             and valid[peer,origin] and versions[peer,origin] <= r-1]
                if chosen != min(available):
                    raise ValueError("The archive did not choose the first native supplying slot")
                if len(available)==1:
                    exclusive_ports.add(chosen)
            exclusive += len(exclusive_ports) > 1
        c = counts[label]
        if (c["attempted"] != sum(histogram.values()) or c["new_seals"] != histogram[0]
                or c["productive_updates"] != sum(histogram.values())-histogram[0]
                or c["new_origin_readings"] != sum(values.values())
                or c["counts_by_number_of_arrivals_0_through_6"] != [histogram[i] for i in range(7)]
                or c["counts_by_measured_load"] != [values[i] for i in range(3)]
                or c["exclusive_new_origins_at_multiple_ports"] != exclusive or c["multiple_supplying_ports"] != joint):
            raise ValueError("Whole Level 2 prefix census differs from its archive")
    return {"level": 2, "owners": n, "complete_archive_sha256": source["archive_sha256"],
            "attempted_versions_checked_entry_for_entry": len(records), "elapsed_seconds": elapsed}


def check_selected_journal(sample_records, base):
    receipt = HERE/"runs/level10-observer0.json"
    info = json.loads(receipt.read_text())
    if (info["native_input_provenance"]["rows_sha256"] != base["rows_sha256"]
            or info["native_input_provenance"]["geometry_sha256"] != base["geometry_sha256"]
            or not info["closure_certified"]):
        raise ValueError("Selected full journal does not certify closure on the same inputs")
    total = 0
    for record in sample_records:
        expected = record["new_readings"]
        response = lookup(receipt, version=record["version"], limit=len(expected))
        rows = [{"origin": int(r["origin"]), "sharp_load": r["observed_sharp_load"],
                 "receiving_slot": r["native_slot"], "supplier": int(r["supplier_owner"]),
                 "supplier_version": r["supplier_version"]} for r in response["readings"]]
        if (rows != expected or len(expected) != response["matched_readings"]
                or int(response["observer"]) != record["receiver"]
                or (response["seal_version"] == record["version"]) != record["seal"]):
            raise ValueError("Selected full journal and directly executed local comparisons differ")
        total += len(expected)
    return {"complete_archive_sha256": info["journal_file_sha256"],
            "receiver": int(info["observer_native_address"]), "versions_checked": len(sample_records),
            "new_observations_checked_entry_for_entry": total}


def generate(folder, destination):
    base = json.loads((folder/"base_provenance.json").read_text())
    n = base["owners"]
    if base["level"]!=10 or n!=20*4**10 or base["seed"]!=2026120113:
        raise ValueError("Expected the original complete Level 10 benchmark preparation")
    required = {"neighbors.u32": base["geometry_sha256"]["neighbors.u32"],
                "reverse.u8": base["geometry_sha256"]["reverse.u8"], "rows.u8": base["rows_sha256"]}
    for name, expected in required.items():
        if digest(folder/name)!=expected:
            raise ValueError(f"Different native source: {name}")
    with TemporaryDirectory(prefix="v3-prefix-") as scratch:
        temp = Path(scratch)
        exe = temp/"early"
        code = HERE/"early_versions.cpp"
        subprocess.run(["c++","-O3","-std=c++17",code,"-o",exe], check=True)
        calibration = check_small_control(exe, temp)
        counts, sample, seconds = execute(exe, folder, n, "0", temp)
    first, second = counts["version_one"], counts["version_two"]
    primary = json.loads((folder/"summary.json").read_text())
    enrolled = primary["strict_all_owners"] + primary["quiet_all_owners"]
    if (first["attempted"] != n or first["new_origin_readings"] != 2*enrolled
            or second["attempted"] != first["productive_updates"]):
        raise ValueError("Coverage differs from all native observers and mutually enrolled gateways")
    graph = np.memmap(folder/"neighbors.u32", mode="r", dtype="<u4", shape=(n,3))
    sample_records = []
    for (owner,r), facts in sorted(sample.items()):
        sample_records.append({"receiver": owner, "version": r, "seal": not facts,
                               "new_readings": [{"origin": origin,"sharp_load": value,"receiving_slot": slot,
                                                 "supplier": int(graph[owner,slot]),"supplier_version": r-1}
                                                for origin,value,slot in facts]})
    counts.update({"release":"20261201-versioned-v3", "native_base":base["release"], "level":10,
                   "seed":base["seed"], "scope":"All native observers on the complete sphere, with two comparisons executed per unsealed observer. A comparison that adds no origin is that observer's one final seal. Other owners may report further versions.",
                   "method":"Each origin's first enrolled native sharp reading is checked at both endpoints. Each first update stores values copied from enrolled neighbors' local origins. Each second update consumes those retained first-version readings from enrolled neighbors, excludes already observed origins and selects the lowest offering native slot. Dispatch reads completed prior versions and introduces no physical clock.",
                   "version_zero_origin_count":n, "observers_remaining_unsealed_after_version_two":second["productive_updates"],
                   "coverage_verified_against_native_gateway_opportunities":enrolled,
                   "base_input_sha256":required, "kernel_source_sha256":digest(code),
                   "observed_selected_owner_prefix":sample_records, "small_control":calibration,
                   "selected_journal_control":check_selected_journal(sample_records, base),
                   "execution_elapsed_seconds":seconds})
    destination.write_text(json.dumps(counts, indent=2)+"\n")
    return counts


if __name__=="__main__":
    cli=ArgumentParser(description=__doc__)
    cli.add_argument("geometry",type=Path)
    cli.add_argument("--output",type=Path,default=HERE/"runs/level10-all-observers-prefix.json")
    args=cli.parse_args()
    result=generate(args.geometry,args.output)
    print(json.dumps({k:result[k] for k in ("version_one","version_two","small_control")},indent=2))
