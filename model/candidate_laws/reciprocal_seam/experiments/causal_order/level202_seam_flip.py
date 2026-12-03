"""Audit paired sharp-load interventions on the coupled-v2 Level 202 preparation.

Pass the buffered replay directory, --tables tables.bin, and --output FILE.
The component census tests each eligible pair. The maximum-distance example
also gets two complete native runs, with all end-of-batch and terminal rows.
Temporary compiled files and raw rows are discarded after verification.


Historical replay of the registered December 1 preparation. Its material detector and archive identifiers belong to that acquisition.
"""
import argparse
from hashlib import file_digest
import json
from pathlib import Path
import sys
import subprocess
from tempfile import TemporaryDirectory

import numpy as np

if __package__:
    from .level202_primary import HASHES, require
else:
    from level202_primary import HASHES, require


HERE = Path(__file__).resolve().parent
if not __package__:
    sys.path.insert(0, str(HERE.parents[4]))
from model.candidate_laws.reciprocal_seam_history.source import stage_sources
KERNEL_DIGEST = "c2751a6c879fdcdd7e0c413db530b22a21475b14330233f9d540716eaeb470b1"
BOUNDARY_DIGEST = "9cceed1615df16993ec3b632e64040dcf1f35420dfbe9241aca5100e2efaa711"
TABLE_DIGEST = "7537d4f64fd7e4e39cc2ed1dc9587b0639efaa67f6c8f4ee206e61fcf82be13a"
PORT_DIGEST = "ee1c19eea1db4f74fe4c2a88cdb48736413dad6377454cb24ddbe8305bb8632a"


def digest(path):
    with path.open("rb") as stream:
        return file_digest(stream, "sha256").hexdigest()


def compile_program(source, target, include):
    subprocess.run(["c++", "-std=c++17", "-O2", "-I", include, source, "-o", target], check=True)


def verify_rows(baseline_file, reversed_file, folder, n, example):
    rows = np.memmap(baseline_file, dtype="u1", mode="r", shape=(n, 48))
    changed = np.memmap(reversed_file, dtype="u1", mode="r", shape=(n, 48))
    graph = np.memmap(folder/"neighbors.u32", dtype="<u4", mode="r", shape=(n, 3))
    back = np.memmap(folder/"reverse.u8", dtype="u1", mode="r", shape=(n, 3))
    source = example["source_buffer_indices"]
    require(rows[source, 0].tolist() == example["initial_loads"], "Source has wrong baseline loading")
    require(changed[source, 0].tolist() == example["initial_loads"][::-1], "Draws were not swapped")
    initial, homes, seams = [], [], []
    reciprocal_differences = 0
    for start in range(0, n, 100000):
        left, right = rows[start:start+100000], changed[start:start+100000]
        require(left[:, 7:22] == right[:, 7:22], "Sealed consent, ballot or native Book depth changed")
        initial.extend((start+np.flatnonzero(left[:, 0] != right[:, 0])).tolist())
        for index in np.flatnonzero(left[:, 1] != right[:, 1]):
            homes.append([int(start+index), int(left[index, 1]), int(right[index, 1])])
        owner_in_chunk, slot = np.nonzero((left[:, 4:7] >> 4) != (right[:, 4:7] >> 4))
        reciprocal_differences += len(slot)
        for index, s in zip(owner_in_chunk, slot):
            u, v = int(start+index), int(graph[start+index, s])
            r = int(back[u, s])
            require(v < n and r < 3 and graph[v, r] == u, "Invalid changed gateway")
            code, flipped = int(left[index, 4+s] >> 4), int(right[index, 4+s] >> 4)
            require(code in (0, 1) and flipped == 1-code, "Decision change is not strict/quiet")
            require(int(rows[v, 4+r] >> 4) == code and int(changed[v, 4+r] >> 4) == flipped,
                    "Peers disagree on the changed shared decision")
            if u < v:
                seams.append([u, v, code])
    require(sorted(initial) == sorted(source), "Unexpected changes to sealed preparations")
    require(sorted(homes) == sorted(example["changed_homes_with_original_and_reversed_settled_load"]),
            "Native settled readouts disagree with the component census")
    require(reciprocal_differences == 2*len(seams)
            and sorted(seams) == sorted(example["changed_seams_in_service_order_with_original_strict_bit"]),
            "Native shared decisions disagree with the component census")
    require(sum(after-before for _, before, after in homes) == 0, "Settled total load changed")
    receiver = example["receiver_buffer_index"]
    require([int(rows[receiver, 1]), int(changed[receiver, 1])] == example["settled_loads_original_reversed"],
            "Farthest receiver readouts disagree")
    # Independent shortest-path check over all native links, including singles
    # and unenrolled gateways. Stop at the first shell containing the receiver.
    seen, frontier, distance = set(source), set(source), 0
    while receiver not in frontier:
        adjacent = {int(v) for u in frontier for v in graph[u] if v < n}
        frontier = adjacent-seen
        require(bool(frontier), "Receiver unreachable")
        seen.update(frontier)
        distance += 1
    require(distance == example["gateway_distance"], "Receiver's shortest native distance disagrees")
    return {"buffered_owners_compared": n, "sealed_home_loads_changed": len(initial),
            "settled_home_loads_changed": len(homes), "shared_decisions_changed": len(seams),
            "reciprocal_decision_rows_changed": reciprocal_differences, "independent_gateway_distance": distance,
            "change_in_total_settled_load": 0, "all_sealed_offers_ballots_and_book_depths_equal": True,
            "complete_changed_home_and_decision_sets_agree": True}


def run(folder, table):
    files = {folder/k: v for k, v in HASHES.items()}
    files.update({folder/"ports.u8": PORT_DIGEST, table: TABLE_DIGEST})
    for path, expected in files.items():
        require(digest(path) == expected, f"Wrong input: {path.name}")
    summary = json.loads((folder/"summary.json").read_text())
    n, seed = summary["owners_including_halo"], summary["seed"]
    with TemporaryDirectory(prefix="rs-seam-flip-") as temporary:
        scratch = Path(temporary)
        original_dir = stage_sources(scratch)
        source = original_dir / "coupled_run.cpp"
        census_source = HERE/"level202_seam_flip.cpp"
        census = scratch/"census"
        compile_program(census_source, census, original_dir)
        report = json.loads(subprocess.check_output([census, folder, str(n)]))
        require(sum(report["maximum_distance_to_changed_home_histogram"].values()) == report["tested_seams"]
                and sum(report["maximum_distance_to_changed_shared_decision_histogram"].values()) == report["tested_seams"],
                "Census histograms are incomplete")
        example = report["furthest_changed_home_example"]
        require(example["gateway_distance"] == max(map(int, report["maximum_distance_to_changed_home_histogram"])),
                "Witness did not reach the observed maximum")
        a, b = example["source_buffer_indices"]
        keys = np.memmap(folder/"keys.u64", dtype="<u8", mode="r", shape=(n,))
        base = int(json.loads((folder/"geometry.json").read_text())["address_base"])
        example["source_native_addresses"] = [str(base+int(keys[i])) for i in (a, b)]
        example["receiver_native_address"] = str(base+int(keys[example["receiver_buffer_index"]]))
        original = source.read_text()
        site = "unsigned basis=choice(seed,k,1,7);"
        require(original.count(site) == 1, "Unexpected native basis draw site")
        swap = (f"Key basis_key=k==UINT64_C({int(keys[a])})?UINT64_C({int(keys[b])}):"
                f"k==UINT64_C({int(keys[b])})?UINT64_C({int(keys[a])}):k;\n"
                "            unsigned basis=choice(seed,basis_key,1,7);")
        reversed_source = scratch/"reversed.cpp"
        reversed_source.write_text(original.replace(site, swap))
        raw = {}
        digests = {}
        for label, cpp in (("baseline", source), ("reversed", reversed_source)):
            program = scratch/label
            compile_program(cpp, program, original_dir)
            raw[label] = scratch/f"{label}.rows"
            subprocess.run([program, "--owners", str(n), "--seed", str(seed),
                            "--geometry", folder, "--core", folder/"core-mask.u8",
                            "--keys", folder/"keys.u64", "--tables", table,
                            "--rows", raw[label], "--summary", scratch/f"{label}.json"], check=True)
            digests[label] = digest(raw[label])
        require(digests["baseline"] == HASHES["rows.u8"], "Untreated native run differs from the released rows")
        audit = verify_rows(raw["baseline"], raw["reversed"], folder, n, example)
        audit.update({"raw_rows_sha256": digests, "reversed_kernel_sha256": digest(reversed_source)})
    return {"release": "20261201-coupled-v2", "level": 202, "seed": seed,
            "reporting_owners": summary["reported_owners"], "buffered_owners": n,
            "input_sha256": {path.name: expected for path, expected in files.items()},
            "component_census_source_sha256": digest(census_source),
            "preparation": "On each tested opposite-load enrolled seam, exchange its two sharp basis draws. All other initialization draws, ballots, consent, bookings and the repair operations are fixed.",
            "tested_domain": "Components of mutually enrolled initially extreme neighbours (loads 0 or 2) lying entirely inside the reporting core. Only opposite-load source seams undergo the paired intervention. Prepared singles stay single. Refused edges perform no write, so changes to strict decisions or settled home load cannot cross a component boundary.",
            "distance": "Shortest number of native gateway hops from either source endpoint. A changed shared decision is attributed to both readers. Histogram key -1 means no changed record of the specified type. Distance is spatial; each intervention compares separately completed observer histories.",
            "census": report, "independent_full_native_replay_of_maximum": audit}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("buffered_replay", type=Path)
    parser.add_argument("--tables", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    result = run(args.buffered_replay, args.tables)
    args.output.write_text(json.dumps(result, indent=2)+"\n")
