"""Generate a complete coupled preparation and retain the native owner rows."""
from dataclasses import dataclass
from hashlib import sha256
import json
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

import numpy as np

from ..experiments.neutral_current.native_preparation import TABLE_HASH, build_table
from ..replay import topology
from .coupled_decode import decode_record


HERE = Path(__file__).resolve().parent
BASE_RELEASE = "20261201-coupled-v2"
PILOT_SEED = 2026120113
KERNEL_HASH = "c2751a6c879fdcdd7e0c413db530b22a21475b14330233f9d540716eaeb470b1"
BOUNDARY_HASH = "9cceed1615df16993ec3b632e64040dcf1f35420dfbe9241aca5100e2efaa711"
GEOMETRY = ("neighbors.u32", "reverse.u8", "ports.u8")


@dataclass
class PreparedSphere:
    graph: np.ndarray
    reverse: np.ndarray
    ports: np.ndarray
    rows: np.ndarray
    summary: dict
    provenance: dict

    def observer(self, owner, cut=2):
        schema = json.loads((HERE / "row_schema.json").read_text())
        gateways = []
        for slot, peer in enumerate(self.graph[owner]):
            back = self.reverse[owner, slot]
            gateways.append({"owner": str(peer), "local_port": int(self.ports[owner, slot]),
                             "peer_port": int(self.ports[peer, back])})
        return {"owner": str(owner), "gateways": gateways,
                "record": decode_record(self.rows[owner].tobytes(), schema=schema, round_cut=cut)}


def native_geometry(level, fixture):
    if level <= 2:
        return topology(level, fixture["native_root"])[:3]

    # Use the full native port assignment of the sphere producer for larger refinements.
    sibling = HERE.parents[4] / "oph-model-sim"
    if sibling.is_dir() and str(sibling) not in sys.path:
        sys.path.append(str(sibling))
    try:
        from oph_model_sim import bigboard
    except ModuleNotFoundError as exc:
        if exc.name != "oph_model_sim":
            raise
        raise RuntimeError("Sphere levels above 2 require the oph-model-sim package or sibling checkout") from exc
    from model.experiments.mamenas_visser_formation.geometry import neighbors

    board = bigboard.compose(level, chunk=1 << 15, workers=2)
    root = fixture["native_root"]
    root_arrays = (np.array([r["neighbors"] for r in root], dtype=np.int32),
                   np.array([r["reciprocal_slots"] for r in root], dtype=np.uint8))
    graph, reverse = neighbors(root_arrays, level, 0, 20 * 4**level)
    if not np.array_equal(graph, board["nbr"]) or not np.array_equal(reverse, board["nslot"]):
        raise ValueError("Native ports and deposited gateway recursion disagree")
    return graph.astype("<u4"), reverse, board["port"]


def prepared_sphere(level, seed=PILOT_SEED, *, table=None):
    if level < 1 or level > 13:
        raise ValueError("Complete coupled spheres require a refined sibling gateway and 32-bit owner indices (levels 1–13)")
    if not 0 <= seed < 2**64:
        raise ValueError("Seed must fit in 64 unsigned bits")
    if sys.byteorder != "little":
        raise RuntimeError("The deposited coupled binary tables and rows require little-endian execution")
    kernel_file = HERE / "coupled_run.cpp"
    if (sha256(kernel_file.read_bytes()).hexdigest() != KERNEL_HASH
            or sha256((HERE / "boundary_closure.hpp").read_bytes()).hexdigest() != BOUNDARY_HASH):
        raise ValueError("Native kernel or boundary header differs from the coupled release")
    fixture = json.loads((HERE.parent / "replay/pilot.json").read_text())
    graph, reverse, ports = native_geometry(level, fixture)
    arrays = (graph, reverse, ports)
    geometry_digest = {name: sha256(array).hexdigest() for name, array in zip(GEOMETRY, arrays, strict=True)}
    if level == fixture["level"] and any(fixture["input_sha256"][k] != v for k, v in geometry_digest.items()):
        raise ValueError("Native pilot geometry differs from its registered receipt")
    with TemporaryDirectory(prefix="reciprocal-seam-") as directory:
        work = Path(directory)
        for name, array in zip(GEOMETRY, arrays, strict=True):
            array.tofile(work / name)
        detector_table = Path(table).resolve() if table is not None else build_table(work)
        if sha256(detector_table.read_bytes()).hexdigest() != TABLE_HASH:
            raise ValueError("Detector table differs from the coupled release")
        kernel = work / "coupled_run"
        subprocess.run(["c++", "-O2", "-std=c++17", kernel_file, "-o", kernel], check=True)
        subprocess.run([kernel, "--geometry", work, "--owners", str(len(graph)), "--seed", str(seed),
                        "--keys", "implicit", "--core", "all", "--tables", detector_table,
                        "--rows", work / "rows.u8", "--summary", work / "summary.json"], check=True)
        rows = np.fromfile(work / "rows.u8", dtype=np.uint8).reshape(len(graph), 48)
        summary = json.loads((work / "summary.json").read_text())
    row_digest = sha256(rows).hexdigest()
    if level == 2 and seed == PILOT_SEED:
        if row_digest != json.loads((HERE / "pilot-audit.json").read_text())["full_row_digest"]:
            raise ValueError("Native owner rows differ from the registered 320-observer pilot")
    return PreparedSphere(graph, reverse, ports, rows, summary,
                          {"release": BASE_RELEASE, "kernel_sha256": KERNEL_HASH,
                           "boundary_header_sha256": BOUNDARY_HASH, "table_sha256": TABLE_HASH,
                           "geometry_sha256": geometry_digest, "rows_sha256": row_digest})
