"""Measure the three primary depth relations on complete native v2 spheres.

Run with Python 3.11+, numpy, scipy, a C++17 compiler and the sibling
oph-model-sim checkout. --table accepts the released response table. If
omitted, build_table regenerates it from the candidate source. The default
four explicit preparations are reused at each level.


Historical replay of the registered December 1 preparation. Its material detector and archive identifiers belong to that acquisition.
"""
import argparse
from hashlib import file_digest, sha256
import json
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

import numpy as np

from level202_primary import require
from level202_succession import PrimaryBatch, census

HERE = Path(__file__).resolve().parent
CANDIDATE = HERE.parents[1]
RER = CANDIDATE.parents[2]
sys.path.insert(0, str(RER))
from model.candidate_laws.reciprocal_seam.experiments.neutral_current.native_preparation import TABLE_HASH, build_table
from model.experiments.mamenas_visser_formation.geometry import neighbors
from model.candidate_laws.reciprocal_seam_history.source import stage_sources
from model.candidate_laws.reciprocal_seam.coupled.geometry import pilot_geometry

KERNEL_HASH = "c2751a6c879fdcdd7e0c413db530b22a21475b14330233f9d540716eaeb470b1"
DEFAULT_SEEDS = (2026120113, 2026120202, 2026120114, 2026120115)


def digest(path):
    with path.open("rb") as data:
        return file_digest(data, "sha256").hexdigest()


class CompleteBatch(PrimaryBatch):
    def __init__(self, graph, back, rows, summary):
        self.n = len(graph)
        self.graph, self.back, self.rows, self.summary = graph, back, rows, summary
        self.depth = rows[:, 8:14].view("<u2")
        self.core = np.ones(self.n, dtype=np.uint8)
        self.keys = np.arange(self.n, dtype=np.uint32)


def geometry(level, simulator, work, fixture):
    sys.path.insert(0, str(simulator))
    from oph_model_sim import bigboard

    n = 20 * 4**level
    board = bigboard.compose(level, chunk=1 << 15, workers=2)
    root = fixture["native_root"]
    root_arrays = (np.array([r["neighbors"] for r in root], dtype=np.int32),
                   np.array([r["reciprocal_slots"] for r in root], dtype=np.uint8))
    graph, back = neighbors(root_arrays, level, 0, n)
    require((graph == board["nbr"]) & (back == board["nslot"]), "Board differs from registered recursion")
    graph, ports = graph.astype("<u4"), board["port"]
    require((ports < 12) & (np.sort(ports, axis=1) != np.roll(np.sort(ports, axis=1), 1, axis=1)),
            "Invalid or repeated native port")
    owner_ids = np.arange(n)
    for s in range(3):
        require((graph[graph[:, s], back[:, s]] == owner_ids) & (back[graph[:, s], back[:, s]] == s),
                "Nonreciprocal native seam")
    hashes = {}
    for name, data in (("neighbors.u32", graph), ("reverse.u8", back), ("ports.u8", ports)):
        data.tofile(work / name)
        hashes[name] = sha256(data.tobytes()).hexdigest()
        if level == fixture["level"]:
            require(hashes[name] == fixture["input_sha256"][name], f"Pilot geometry differs: {name}")
    return graph, back, hashes


def read_from(batch, bins):
    """Authenticate every enrolled pre-load against its initial or strict writer."""
    rows = batch.rows
    material = rows[:, 0].copy()
    prior_strict = np.zeros(batch.n, dtype=np.uint16)
    dependent = 0
    strict_count = 0
    for q, codes in enumerate(bins[1:], start=1):
        a, s, b = batch.endpoints(codes)
        receipt = rows[a, 4 + s]
        require((material[a] == (receipt & 3)) & (material[b] == (receipt >> 2 & 3)),
                "Retained pre-load fails last-write replay")
        strict = np.abs(material[a].astype(np.int8) - material[b]) == 2
        require(strict == (receipt >> 4 == 1), "Guard disagrees")
        depends = (prior_strict[a] > 0) | (prior_strict[b] > 0)
        require(~(strict & depends), "Strict writer consumes an earlier material write")
        dependent += int(depends.sum())
        strict_count += int(strict.sum())
        aa, bb, ss = a[strict], b[strict], s[strict]
        require((rows[aa, 3] == ss) & (rows[bb, 3] == batch.back[aa, ss]), "Strict partner differs")
        material[aa] = material[bb] = 1
        prior_strict[aa] = prior_strict[bb] = q
    require((material == rows[:, 1]) & ((prior_strict > 0) == (rows[:, 2] == 2)), "Settled row differs")
    require(strict_count == batch.summary["strict_all_owners"], "Missing strict receipt")
    return 1 + int(dependent > 0), dependent


def execute(kernel, table, folder, graph, back, seed):
    path = folder / f"{seed}.u8"
    summary_file = folder / "summary.json"
    subprocess.run([kernel, "--geometry", folder, "--owners", str(len(graph)), "--seed", str(seed),
                    "--keys", "implicit", "--core", "all", "--tables", table, "--rows", path,
                    "--summary", summary_file], check=True)
    summary = json.loads(summary_file.read_text())
    rows = np.memmap(path, dtype=np.uint8, mode="r", shape=(len(graph), 48))
    batch = CompleteBatch(graph, back, rows, summary)
    bins = batch.ordered_seams()
    succession = census(batch, bins, False)
    primary, dependent = read_from(batch, bins)
    require(succession["enrolled_comparisons"] + summary["abstained_all_owners"] == 3 * len(graph) // 2,
            "Incomplete closed-sphere comparison count")
    return {"seed": seed, "rows_sha256": digest(path),
            "strict_seams": summary["strict_all_owners"], "enrolled": succession["enrolled_comparisons"],
            "seams_reading_earlier_writes": dependent, "primary_read_from_height_edges": primary,
            "endpoint_succession_max_seam_events": succession["maximum_seam_events"],
            "maximum_book_depth": summary["max_dependency_depth"]}


def run(args):
    source = CANDIDATE / "coupled"
    pilot = json.loads((source / "pilot-audit.json").read_text())
    fixture = pilot_geometry()
    result = {"release": "20261201-coupled-v2", "kernel_sha256": KERNEL_HASH, "table_sha256": TABLE_HASH,
              "geometry_method": "Native oph_model_sim.bigboard.compose, checked against registered neighbor and reciprocal-slot recursion at every level, and all three original geometry arrays at the pilot.",
              "geometry_source_sha256": {name: digest(args.simulator / "oph_model_sim" / name)
                                          for name in ("bigboard.py", "boards.py")},
              "scope": "Complete spheres. All native owners and mutually enrolled primary seams included. A root preparation has height zero. Each endpoint-succession count is the number of seam comparisons, and exceeds the number of seam-to-seam steps by one. Book grades describe conflict-resource precedence.",
              "seeds": list(args.seeds), "levels": []}
    with TemporaryDirectory(prefix="reciprocal-seam-depth-") as tmp:
        scratch = Path(tmp)
        kernel_file = stage_sources(scratch) / "coupled_run.cpp"
        require(digest(kernel_file) == KERNEL_HASH, "Unregistered kernel")
        table = args.table.resolve() if args.table else build_table(scratch)
        require(digest(table) == TABLE_HASH, "Unregistered response table")
        kernel = scratch / "coupled_run"
        subprocess.run(["c++", "-O2", "-std=c++17", kernel_file, "-o", kernel], check=True)
        for level in args.levels:
            with TemporaryDirectory(prefix=f"L{level}-", dir=scratch) as level_tmp:
                work = Path(level_tmp)
                graph, back, hashes = geometry(level, args.simulator, work, fixture)
                runs = [execute(kernel, table, work, graph, back, seed) for seed in args.seeds]
                for r in runs:
                    if level == fixture["level"] and r["seed"] == pilot["seed"]:
                        require(r["rows_sha256"] == pilot["full_row_digest"], "Pilot row digest differs")
                        result["verified_complete_pilot_sha256"] = r["rows_sha256"]
                spread = {key: [min(r[key] for r in runs), max(r[key] for r in runs)]
                          for key in ("primary_read_from_height_edges", "endpoint_succession_max_seam_events",
                                      "maximum_book_depth")}
                result["levels"].append({"level": level, "owners": len(graph), "geometry_sha256": hashes,
                                         "range_across_preparations": spread, "runs": runs})
                print(f"Level {level}, {len(graph)} owners, {spread}", file=sys.stderr, flush=True)
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--simulator", type=Path, default=RER.parent / "oph-model-sim")
    parser.add_argument("--table", type=Path)
    parser.add_argument("--levels", nargs="+", type=int, default=list(range(1, 9)))
    parser.add_argument("--seeds", nargs="+", type=int, default=DEFAULT_SEEDS)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    args.output.write_text(json.dumps(run(args), indent=2) + "\n")
