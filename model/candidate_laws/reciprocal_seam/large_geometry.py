"""Write the native whole-sphere geometry for the registered Reciprocal Seam observer run.

Usage from the RER root: python3 -B -m model.candidate_laws.reciprocal_seam.large_geometry
LEVEL OUTPUT_DIRECTORY. The published pilot root and the native simulator fix
the identifiers, orientations and port assignments. The completion receipt
is written after the three native arrays have been audited.
"""
import argparse
import fcntl
from hashlib import file_digest
import json
from pathlib import Path
import sys
from tempfile import TemporaryDirectory
from time import monotonic

import numpy as np

from model.experiments.mamenas_visser_formation.geometry import neighbors
from .coupled.geometry import pilot_geometry


HERE = Path(__file__).resolve().parent
RER = HERE.parents[2]
CHUNK = 32_768


def digest(path):
    with path.open("rb") as stream:
        return file_digest(stream, "sha256").hexdigest()


def write_geometry(level, output, simulator=None):
    if not 1 <= level <= 13:
        raise ValueError("Native refined sibling gateways and signed 32-bit cell indices require levels 1–13")
    if sys.byteorder != "little":
        raise ValueError("The native producer requires little-endian arrays")
    output = Path(output)
    output.mkdir(parents=True, exist_ok=True)
    with (output / ".geometry.lock").open("ab") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        return _materialize(level, output, simulator)


def _materialize(level, output, simulator):
    if (output / "geometry.json").exists():
        receipt = json.loads((output / "geometry.json").read_text())
        if (receipt["level"] != level or receipt["owners"] != 20*4**level
                or set(receipt["geometry_sha256"]) != {"neighbors.u32", "reverse.u8", "ports.u8"}):
            raise ValueError("Existing geometry receipt has a different level or output schema")
        for name, expected in receipt["geometry_sha256"].items():
            if digest(output / name) != expected:
                raise ValueError(f"Existing geometry digest differs: {name}")
        return receipt
    if simulator is None:
        simulator = RER.parent / "oph-model-sim"
    sys.path.insert(0, str(simulator))
    from oph_model_sim import bigboard

    fixture = pilot_geometry()["native_root"]
    root = (np.array([row["neighbors"] for row in fixture], dtype=np.int32),
            np.array([row["reciprocal_slots"] for row in fixture], dtype=np.uint8))
    timer = monotonic()
    with TemporaryDirectory(prefix=".geometry-", dir=output) as temporary:
        temp = Path(temporary)
        vertices, faces, graph, reverse = bigboard.tower(level, chunk=CHUNK, workers=2)
        centers, ports, clashes, fragile = bigboard.ports(vertices, faces, graph, chunk=CHUNK, workers=2)
        del vertices, faces, centers
        n = 20 * 4**level
        if any(a.shape != (n, 3) for a in (graph, reverse, ports)):
            raise ValueError("Incomplete sphere arrays")
        slots = np.arange(3)
        for start in range(0, n, CHUNK):
            stop = min(start+CHUNK, n)
            g, rev, p = graph[start:stop], reverse[start:stop], ports[start:stop]
            expected, expected_rev = neighbors(root, level, start, stop)
            if (not np.array_equal(g, expected) or not np.array_equal(rev, expected_rev)
                    or not np.all(graph[g, rev] == np.arange(start, stop)[:, None])
                    or not np.all(reverse[g, rev] == slots)
                    or np.any(p >= 12) or np.any(np.diff(np.sort(p, axis=1), axis=1) == 0)):
                raise ValueError(f"Native rooted geometry or reciprocal port audit failed at {start}")
        arrays = {"neighbors.u32": graph.view("<u4"), "reverse.u8": reverse, "ports.u8": ports}
        for name, data in arrays.items():
            data.tofile(temp / name)
        hashes = {name: digest(temp / name) for name in arrays}
        if level == 8:
            calibration = json.loads((HERE / "runs" / "level8-observer0.json").read_text())
            if hashes != calibration["native_input_provenance"]["geometry_sha256"]:
                raise ValueError("All-owner arrays differ from the registered Level 8 witness")
        receipt = {
            "level": level, "owners": n, "coverage": "complete native sphere", "chunk_owners": CHUNK,
            "geometry_sha256": hashes, "geometry_bytes": {name: v.nbytes for name, v in arrays.items()},
            "gateway_clashes_repaired_by_native_assignment": int(clashes),
            "numerically_fragile_gateway_choices": int(fragile),
            "all_reciprocal_slots_and_rooted_gateway_ids_rechecked": True,
            "native_geometry_sources_sha256": {
                name: digest(Path(bigboard.__file__).parent / name) for name in ("bigboard.py", "boards.py")},
            "elapsed_seconds": round(monotonic()-timer, 3), "peak_rss_bytes": bigboard.peak_rss(),
        }
        (temp / "geometry.json").write_text(json.dumps(receipt, indent=2)+"\n")
        for name in (*arrays, "geometry.json"):
            (temp / name).replace(output / name)
    return receipt


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("level", type=int)
    parser.add_argument("output", type=Path)
    parser.add_argument("--simulator", type=Path)
    args = parser.parse_args()
    print(json.dumps(write_geometry(args.level, args.output, args.simulator), indent=2))
