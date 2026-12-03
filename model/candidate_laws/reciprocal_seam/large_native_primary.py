"""Run the registered native preparation against already certified disk-backed sphere geometry."""
import argparse
from hashlib import file_digest
import json
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory
from time import monotonic

from .coupled.native import BASE_RELEASE, BOUNDARY_HASH, HERE as COUPLED, KERNEL_HASH, PILOT_SEED, calibrated_table
from .electric_archive import acquire as acquire_electric
from .experiments.neutral_current.native_preparation import TABLE_HASH


def digest(path):
    with path.open("rb") as stream:
        return file_digest(stream, "sha256").hexdigest()


def prepare(folder, level, seed=PILOT_SEED, table=None):
    n = 20 * 4**level
    if not 1 <= level <= 13 or not 0 <= seed < 2**64:
        raise ValueError("Native owner indices or preparation seed exceed the registered range")
    geometry = json.loads((folder / "geometry.json").read_text())
    if geometry["owners"] != n or geometry["level"] != level:
        raise ValueError("Certified sphere geometry differs from the requested preparation")
    hashes = {}
    for name, owner_bytes in (("neighbors.u32", 12), ("reverse.u8", 3), ("ports.u8", 3)):
        path = folder / name
        if path.stat().st_size != n * owner_bytes:
            raise ValueError(f"Wrong complete-sphere geometry size for {name}")
        hashes[name] = digest(path)
        if hashes[name] != geometry["geometry_sha256"][name]:
            raise ValueError(f"Geometry digest differs for {name}")
    source, header = COUPLED / "coupled_run.cpp", COUPLED / "boundary_closure.hpp"
    if digest(source) != KERNEL_HASH or digest(header) != BOUNDARY_HASH:
        raise ValueError("Material producer differs from the registered electric kernel")
    registered = folder / "base_provenance.json"
    with TemporaryDirectory(prefix="large-native-", dir=folder) as temp:
        work = Path(temp)
        tables = table.resolve() if table is not None else calibrated_table(work)
        if digest(tables) != TABLE_HASH:
            raise ValueError("Detector table differs from its registered digest")
        if registered.exists():
            saved = json.loads(registered.read_text())
            if (saved["level"] == level and saved["seed"] == seed
                    and saved["release"] == BASE_RELEASE and saved["geometry_sha256"] == hashes
                    and saved["kernel_sha256"] == KERNEL_HASH and saved["boundary_header_sha256"] == BOUNDARY_HASH
                    and saved["table_sha256"] == TABLE_HASH and saved["rows_sha256"] == digest(folder/"rows.u8")
                    and saved["summary_sha256"] == digest(folder/"summary.json")):
                electric = acquire_electric(folder, seed)
                if saved.get("electric_sha256") != electric["electric_sha256"]:
                    raise ValueError("Complete-sphere electric cohort differs from the registered preparation")
                return saved
            raise ValueError("The directory already contains a different certified preparation")
        binary = work / "coupled_run"
        subprocess.run(["c++", "-O2", "-std=c++17", source, "-o", binary], check=True)
        start = monotonic()
        subprocess.run([binary, "--geometry", folder, "--owners", str(n), "--seed", str(seed),
                        "--keys", "implicit", "--core", "all", "--tables", tables,
                        "--rows", work/"rows.u8", "--summary", work/"summary.json"], check=True)
        elapsed = monotonic() - start
        report = json.loads((work/"summary.json").read_text())
        offers = report["processed_gateway_opportunities_all_owners"]
        statuses = report["core_probe_status_counts"]
        if (report["reported_owners"] != n or report["owners_including_halo"] != n or report["seed"] != seed
                or not report["all_core_dependencies_certified"] or (work/"rows.u8").stat().st_size != 48*n
                or offers != 3*n//2 or report["row_bytes"] != 48 or sum(statuses) != n
                or sum(report[k+"_all_owners"] for k in ("strict", "quiet", "abstained")) != offers
                or any(sum(report[k]) != statuses[1] for k in
                       ("core_trial_counts", "core_signed_chart_counts", "core_analyzer_counts"))):
            raise ValueError("Native source did not produce consistent complete-sphere totals")
        electric = acquire_electric(work, seed, geometry=folder)
        receipt = {
            "release": BASE_RELEASE, "level": level, "seed": seed, "owners": n,
            "kernel_sha256": KERNEL_HASH, "boundary_header_sha256": BOUNDARY_HASH,
            "table_sha256": TABLE_HASH, "geometry_sha256": hashes,
            "rows_sha256": digest(work/"rows.u8"), "summary_sha256": digest(work/"summary.json"),
            "row_bytes": 48, "rows_file_bytes": 48*n, "material_execution_seconds": round(elapsed, 3),
            "electric_sha256": electric["electric_sha256"], "electric_record_bytes": electric["record_bytes"],
        }
        (work/"base_provenance.json").write_text(json.dumps(receipt, indent=2)+"\n")
        for name in ("rows.u8", "summary.json", "electric.i8", "electric-summary.json", "base_provenance.json"):
            (work/name).replace(folder/name)
    return receipt


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("geometry", type=Path)
    parser.add_argument("--level", type=int, required=True)
    parser.add_argument("--seed", type=int, default=PILOT_SEED)
    parser.add_argument("--table", type=Path)
    args = parser.parse_args()
    print(json.dumps(prepare(args.geometry, args.level, args.seed, args.table), indent=2))
