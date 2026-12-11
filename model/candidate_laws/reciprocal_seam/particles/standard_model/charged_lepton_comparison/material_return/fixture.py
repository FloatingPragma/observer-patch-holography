"""Verify the original birth and compile the port route on that measured gateway."""
import argparse
import json
from pathlib import Path

import networkx as nx
import numpy as np

from model.candidate_laws.reciprocal_seam.openwave.flux_settling_20261203.small_slice_leptons.measure import Native, digest
from model.executable_model.carrier import CELL_SEAMS
from model.experiments.joined_seam.current_epoch import gateway_clock_transfer, oriented_cell_frames
from ..face import MANIFEST, RUN, gateway


HERE = Path(__file__).resolve().parent


def root_frame(port, rotations):
    return min(p for p in rotations if p[0] == port)


def fixture(observations):
    receipt = json.loads((HERE.parent / "readings.json").read_bytes())["archive"]["marked_turn"]
    run = observations / RUN
    manifest, material = run / "manifest.json", run / "material"
    assert digest(manifest) == MANIFEST
    reg = json.loads(manifest.read_bytes())
    files = {Path(k).name: v["sha256"] for k, v in reg["files"].items() if "/material/" in k}
    native = Native(material, manifest, {"registry_sha256": MANIFEST, "files": files})
    for name in ("geometry.json","ports.u8"):
        assert digest(material / name) == files[name]
    ports = np.memmap(material / "ports.u8", "u1", "r", shape=(native.size, 3))

    def row(owner):
        i = int(np.searchsorted(native.key, owner))
        assert int(native.key[i]) == owner and native.core[i]
        return i

    start = receipt["birth_edge"]
    rim = receipt["rim"][start:] + receipt["rim"][:start]
    for edge in [*rim, receipt["parking_gateway"]]:
        assert gateway(native, ports, row(edge["owners"][0]), edge["slots"][0]) == edge
    source, receiver = rim[0]["owners"]
    s, r = row(source), row(receiver)
    tag, copy = native.delivery(s, r)
    assert tag == "lower_z" and int(copy["receiver"])-native.base == receipt["archived_lower_receiver"]
    loads = [int(native.rows[i, 4+j]) & 3 for i, j in zip((s,r), rim[0]["slots"], strict=True)]
    assert loads == receipt["precursor_loads"] == [0, 2]
    ds = native.rows[s]
    exposures = [int.from_bytes(ds[i:i+2].tobytes(), "little") for i in (40,42)]
    graph = nx.Graph(CELL_SEAMS)
    frame = np.array(oriented_cell_frames()[0], dtype=float)
    face = [0, 1, 5]  # First triangular face incident to canonical port zero in CELL_SEAMS.
    gram_sign = np.linalg.det(frame[:, face])
    rotations = []
    for rotation in nx.isomorphism.GraphMatcher(graph, graph).isomorphisms_iter():
        ordered = tuple(rotation[k] for k in range(12))
        if np.linalg.det(frame[:, [ordered[k] for k in face]]) * gram_sign > 0:
            rotations.append(ordered)
    assert len(rotations) == 60
    a, b = [root_frame(p, rotations) for p in rim[0]["ports"]]
    translate = (*a, *(12+p for p in b))
    canonical = gateway_clock_transfer()["isolated_seam_dwell_order"]
    contacts = [[translate[i], translate[j]] for i,j in canonical]
    gate = {a[0], b[0]+12}
    assert all(({i,j} == gate if i//12 != j//12 else graph.has_edge(i%12,j%12)) for i,j in contacts)
    return dict(manifest_sha256=MANIFEST, input_sha256={**native.hashes, "ports.u8": files["ports.u8"],
                                                       "geometry.json": files["geometry.json"]},
                run=RUN, release=reg["release"], face=receipt["face_id"],
                base=str(native.base), rim=[edge["owners"][0] for edge in rim],
                parked=receipt["parking_gateway"]["owners"][1], precursor_loads=loads,
                archived_lower_copy=copy, archived_source_exposures_pi_over_six=exposures,
                gateway_ports=rim[0]["ports"], source_frame=a, receiver_frame=b,
                triangle_at_source=[a[k] for k in face], triangle_at_receiver=[b[k] for k in face],
                contacts=contacts)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("observations", type=Path)
    args = parser.parse_args()
    print(json.dumps(fixture(args.observations), indent=2))
