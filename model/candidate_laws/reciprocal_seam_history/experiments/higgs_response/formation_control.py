"""Test whether removing strict formations changes existing gauge and clock readouts.

Inputs are the buffered level-202 native replay (geometry and rows.u8) and
the frozen production tables.bin. Use --output to save the paired census.
The common random draws compare the same apparatus on the same admitted
addresses under a change in initial preparation. The sphere is not resampled.
"""
import argparse
from hashlib import file_digest
import json
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

import numpy as np


SOURCE = Path(__file__).resolve().parents[3] / "reciprocal_seam/coupled"
# Both identities come from the deposited level-202 run and cross-machine audit.
RAW_HASH = "83965676b8958bf9deec4bf25e10e0f74b59e8c2f5d9e1e3e5420aeda701d5c7"
TABLE_HASH = "7537d4f64fd7e4e39cc2ed1dc9587b0639efaa67f6c8f4ee206e61fcf82be13a"


def digest(path):
    with path.open("rb") as stream:
        return file_digest(stream, "sha256").hexdigest()


def compare(directory, treatment, owners):
    graph = np.memmap(directory / "neighbors.u32", dtype="<u4", mode="r", shape=(owners, 3))
    core = np.fromfile(directory / "core.u32", dtype="<u4")
    rows = np.memmap(directory / "rows.u8", dtype="u1", mode="r", shape=(owners, 48))
    control = np.memmap(treatment, dtype="u1", mode="r", shape=(owners, 48))
    tallies = dict(common=0, held_in_both=0, formed_to_held=0, clock_outcome_changed=0,
                   exposure_changed=0, held_comparison_changed=0, held_near_removed_formation=0,
                   held_nearby_comparison_changed=0, held_nearby_clock_changed=0)
    for start in range(0, len(core), 150_000):
        candidates = core[start:start+150_000]
        admitted = (rows[candidates, 22] == 1) & (control[candidates, 22] == 1)
        sources = candidates[admitted]
        a, b = rows[sources], control[sources]
        if np.any(a[:, 23:31] != b[:, 23:31]):
            raise ValueError("Paired address, chart or detector setting changed")
        held = a[:, 2] == 1
        if np.any(b[:, 2] != 1) or not np.all(held | (a[:, 2] == 2)):
            raise ValueError("Unexpected stock type")
        receiver = graph[sources, a[:, 23]]
        hood = np.column_stack((sources, receiver, graph[sources], graph[receiver]))
        if np.any(hood >= owners):
            raise ValueError("Matched station has an unresolved neighbour")
        near = held & np.any(rows[hood, 2] == 2, axis=1)
        clock_changed = a[:, 33] != b[:, 33]
        comparison_changed = np.any(a[:, 31:33] != b[:, 31:33], axis=1)
        tallies["common"] += len(sources)
        tallies["held_in_both"] += int(held.sum())
        tallies["formed_to_held"] += int((~held).sum())
        tallies["clock_outcome_changed"] += int(clock_changed.sum())
        tallies["exposure_changed"] += int(np.any(a[:, 40:44] != b[:, 40:44], axis=1).sum())
        tallies["held_comparison_changed"] += int((held & comparison_changed).sum())
        tallies["held_near_removed_formation"] += int(near.sum())
        tallies["held_nearby_comparison_changed"] += int((near & comparison_changed).sum())
        tallies["held_nearby_clock_changed"] += int((near & clock_changed).sum())
    return tallies


def run(directory, table):
    if digest(directory / "rows.u8") != RAW_HASH or digest(table) != TABLE_HASH:
        raise ValueError("Input differs from the published buffered slice or acquisition table")
    summary = json.loads((directory / "summary.json").read_text())
    owners = summary["owners_including_halo"]
    source_file = SOURCE / "coupled_run.cpp"
    source = source_file.read_text()
    original = "unsigned basis=choice(seed,k,1,7);"
    if source.count(original) != 1:
        raise ValueError("Unknown preparation rule")
    with TemporaryDirectory(prefix="oph-strict-formation-control-") as scratch:
        tmp = Path(scratch)
        fixed = tmp / "fixed_preparation.cpp"
        fixed.write_text(source.replace(original, "unsigned basis=1;"))
        exe = tmp / "run"
        subprocess.run(["c++", "-O3", "-std=c++17", "-I", SOURCE, fixed, "-o", exe], check=True)
        subprocess.run([exe, "--geometry", directory, "--owners", str(owners),
                        "--seed", str(summary["seed"]), "--keys", directory / "keys.u64",
                        "--core", directory / "core-mask.u8", "--tables", table,
                        "--rows", tmp / "rows.u8", "--summary", tmp / "summary.json"], check=True)
        alternate = json.loads((tmp / "summary.json").read_text())
        if alternate["strict_all_owners"] != 0:
            raise ValueError("All-single preparation unexpectedly formed a strict pair")
        tally = compare(directory, tmp / "rows.u8", owners)
    return {
        "release": "20261201-coupled-v2", "level": 202, "seed": summary["seed"],
        "source_sha256": digest(source_file), "baseline_rows_sha256": RAW_HASH,
        "tables_sha256": TABLE_HASH, "reporting_owners": summary["reported_owners"],
        "strict_formations_including_buffer_before": summary["strict_all_owners"],
        "strict_formations_including_buffer_after": alternate["strict_all_owners"],
        "acquired_before": summary["core_probe_status_counts"][1],
        "acquired_after": alternate["core_probe_status_counts"][1],
        "paired_record_counts": tally,
        "local_selection": "A held source and its receiver are admitted under both preparations. At least one endpoint or immediate neighbour carried a strict-formed half in the original run.",
        "paired_readouts": "The four hand click bits, two exposure fields, and two matched held-code outcomes are compared at fixed address and common detector draws. Terminal cohorts that changed stock type enter the clock test only.",
        "scope": "Removing all strict formations changes the booked population. This tests sensitivity of the existing gauge comparisons and hand to that preparation. It neither varies the magnitude of a scalar vacuum nor measures a propagating weak-vector rest gap."
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("buffered_slice", type=Path)
    parser.add_argument("tables", type=Path)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    result = run(args.buffered_slice.resolve(), args.tables.resolve())
    args.output.write_text(json.dumps(result, indent=2)+"\n")
    print(json.dumps(result["paired_record_counts"]))
