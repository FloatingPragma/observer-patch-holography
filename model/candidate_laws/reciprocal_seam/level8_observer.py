"""Regenerate observer zero’s journal from the complete Level 8 electric sphere."""
import argparse
import gzip
import json
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory
from time import monotonic

import numpy as np

from .coupled.native import PILOT_SEED, prepared_sphere
from . import RELEASE
from .level202_observer import FIELDS, check_local_dispatch, file_hash, write_pack


HERE = Path(__file__).resolve().parent


def replay(output, table=None):
    level, owner = 8, 0
    start = monotonic()
    sphere = prepared_sphere(level, PILOT_SEED, table=table)
    prepared_seconds = monotonic() - start
    n = len(sphere.rows)
    deposited = json.loads((HERE / "runs/level8-observer0.json").read_bytes())
    current = deposited["native_input_provenance"]
    if (deposited["release"] != RELEASE or current["release"] != RELEASE
            or current["geometry_sha256"] != sphere.provenance["geometry_sha256"]
            or current["rows_sha256"] != sphere.provenance["rows_sha256"]
            or current["electric_sha256"] != sphere.electric_summary["electric_sha256"]):
        raise ValueError("Native geometry, material or electric readout differs from the deposited Level 8 run")

    output.mkdir(parents=True, exist_ok=True)
    stem = "level8-observer0"
    with TemporaryDirectory(prefix="rs-v3-level8-") as temp:
        work = Path(temp)
        sphere.graph.tofile(work / "neighbors.u32")
        sphere.reverse.tofile(work / "reverse.u8")
        sphere.rows.tofile(work / "rows.u8")
        np.ones(n, dtype="u1").tofile(work / "core-mask.u8")
        np.arange(n, dtype="<u8").tofile(work / "keys.u64")
        subprocess.run(["c++", "-O3", "-std=c++17", HERE / "level202_observer.cpp", "-o", work / "selected"],
                       check=True)
        begin_kernel = monotonic()
        result = subprocess.run([work / "selected", work, str(n), str(owner), work],
                                check=True, capture_output=True, text=True)
        seconds = monotonic() - begin_kernel
        summary = json.loads(result.stdout)
        origins = np.memmap(work / "origins.bin", mode="r", dtype=FIELDS)
        layers = np.bincount(origins["version"])
        last = summary["last_exact_version"]
        if (summary["first_halo_version"] is not None or summary["origin_count"] != len(origins)
                or np.any(np.diff(origins["key"].astype(np.int64)) <= 0)
                or len(layers) != last + 1 or np.any(layers == 0) or layers[0] != 1
                or origins[0]["key"] != owner or origins[0]["port"] != 3
                or np.any(origins["port"][1:] > 2)
                or np.any(origins["load"] != sphere.rows[origins["key"], 0])):
            raise ValueError("Full component and receiver seal check failed")
        control = check_local_dispatch(work, {"owners": n, "center_index": owner}, origins, min(12, last))
        journal = output / f"{stem}-journal.npz"
        write_pack(journal, origins)
        route = (work / "route.txt").read_bytes()
        route_path = output / f"{stem}-route.txt.gz"
        route_path.write_bytes(gzip.compress(route, mtime=0))
        chain = np.loadtxt(work / "route.txt", dtype=np.int64, ndmin=2)
        if (len(chain) != last or chain[0, 0] != owner
                or chain[-1, 3] != summary["deepest_origin_key_offset"]
                or np.any(chain[:-1, 3] != chain[1:, 0])
                or np.any(chain[:, 1] != np.arange(last, 0, -1))
                or np.any(sphere.graph[chain[:, 0], chain[:, 2]] != chain[:, 3])):
            raise ValueError("Incomplete native route to the actual source")
        summary.update({
            "release": RELEASE, "base_release": sphere.provenance["release"], "level": level,
            "base_seed": PILOT_SEED, "reporting_owners": n, "buffered_owners": n,
            "observer_native_address": str(owner), "key_offset_base": "0",
            "scope": "Preselected observer 0's complete history and closure seal on the complete level-8 sphere.",
            "closure_certified": True, "seal_version": last + 1,
            "method": "Exact per-origin arrival and lowest-slot supplier on all mutually enrolled native gateways. The farthest source was propagated forward in two distinct sender orders. The first twelve receiver versions were separately executed under two asynchronous schedules.",
            "native_input_provenance": sphere.provenance,
            "enrolled_seams_on_sphere": sphere.summary["strict_all_owners"] + sphere.summary["quiet_all_owners"],
            "selected_material_hex": sphere.rows[owner].tobytes().hex(),
            "selected_electric_hex": sphere.electric[owner].tobytes().hex(),
            "selected_observer_cut_2": sphere.observer(owner, 2),
            "load_counts": np.bincount(origins["load"], minlength=3).tolist(),
            "ingress_counts_slots_0_1_2_self": np.bincount(origins["port"], minlength=4).tolist(),
            "asynchronous_control": control, "journal": journal.name, "journal_file_bytes": journal.stat().st_size,
            "journal_file_sha256": file_hash(journal), "raw_origin_rows_sha256": file_hash(work / "origins.bin"),
            "route": route_path.name, "route_file_sha256": file_hash(route_path),
            "route_columns": ["receiving_key_offset", "receiving_version", "receiving_native_slot", "supplying_key_offset"],
            "journal_codec": "NPZ sorted native origin IDs as offset_delta. Cumulative version_delta is first arrival. port_and_load divmod 4 gives receiving port and measured load. Slot 3 is the local origin. The nonlocal supplier version is the arrival version minus one.",
            "full_primary_elapsed_seconds": round(prepared_seconds, 3),
            "selected_kernel_elapsed_seconds": round(seconds, 3),
        })
        (output / f"{stem}.json").write_text(json.dumps(summary, indent=2) + "\n")
    return summary


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=HERE / "runs")
    parser.add_argument("--table", type=Path)
    args = parser.parse_args()
    result = replay(args.output, args.table)
    print(f"Level 8 observer 0 acquired {result['origin_count']} readings and sealed at version {result['seal_version']}.")
