"""Rebuild the reciprocal level-six gateway geometry and two freely evolving chambers."""

import argparse
import hashlib
import json
from pathlib import Path
import sys
import tempfile
from zipfile import ZipFile, ZipInfo, ZIP_DEFLATED

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
from scipy.spatial.transform import Rotation

HERE = Path(__file__).resolve().parent
NATIVE = HERE.parents[1] / "native_signal"
sys.path.insert(0, str(NATIVE))
import apparatus  # noqa: E402
from formation import input_file, mv  # noqa: E402
from long_signal import export_board  # noqa: E402
from wide_board import material  # noqa: E402

DESIGN = "6fa436952a486dfbefec6fabbc30551fbf8ebf640f6ab11791dfa9b56f1bb31d"


def put(archive, key, data):
    record = ZipInfo(key, (1980, 1, 1, 0, 0, 0))
    record.compress_type = ZIP_DEFLATED
    archive.writestr(record, data)


def export(name):
    assert hashlib.sha256((HERE / "DESIGN.md").read_bytes()).hexdigest() == DESIGN
    sector, _, neighbours, gates = material()
    original = json.loads((NATIVE / "local_calibrations.json").read_bytes())["rooms"]
    vectors = mv.port_vectors()
    anti = np.all(vectors[0][:, None] == -vectors[0][None, :], axis=-1)
    assert np.array_equal(
        anti, np.all(vectors[1][:, None] == -vectors[1][None, :], axis=-1)
    )
    negative = anti[tuple((gates % 12).T)]
    live = gates[~negative]
    ends = live // 12
    _, components = connected_components(
        coo_matrix((np.ones(len(ends)), ends.T), shape=(len(neighbours),) * 2).tocsr(),
        directed=False,
    )
    hands = []
    for s in (0, 1):
        rotation = apparatus.rotations(0, 11)[8, s]
        axis = Rotation.from_matrix(rotation).as_rotvec()
        axis /= np.linalg.norm(axis)
        x = np.cross(axis, np.eye(3)[np.argmin(abs(axis))])
        x /= np.linalg.norm(x)
        circ = (x - 1j * np.cross(axis, x)) / np.sqrt(2)
        hands.extend(
            (v.real.tolist() + v.imag.tolist())
            for v in ((axis + circ) / np.sqrt(2), (axis + 1j * circ) / np.sqrt(2))
        )
    summary = {
        "design_sha256": DESIGN,
        "cells": len(neighbours),
        "antipode": anti.argmax(axis=1).tolist(),
        "hand_lines": hands,
        "geometry_sources": {},
        "path_cells": [room["cell_ids"] for room in original],
        "rooms": [],
    }
    ref = json.loads((HERE.parent / "common_rulers/results.json").read_bytes())
    summary["reference_gaps"] = [
        ref["spin_calibrations"][f"east-0-{s}"] for s in (0, 1)
    ]
    for n in ("L6.gates", "L6.external", "L6.external2"):
        summary["geometry_sources"][n] = apparatus.digest(input_file(n))
    # Each independently recorded copy contains all four public signs.
    usb = np.fromfile(input_file("L6.gates"), np.uint8).reshape(-1, 3)
    slot = np.full(len(neighbours) * 12, -1, dtype=np.int32)
    slot[(12 * np.arange(len(neighbours))[:, None] + (usb & 15)).ravel()] = np.arange(
        3 * len(neighbours)
    )
    with ZipFile(name, "w") as archive, tempfile.TemporaryDirectory() as scratch:
        put(archive, "gateway_ports.bin", np.asarray(gates, dtype="<u4").tobytes())
        endpoint_slots = slot[gates]
        for raw in ("L6.external", "L6.external2"):
            recorded = np.fromfile(input_file(raw), np.uint8) & 15
            pair = recorded[endpoint_slots]
            assert np.all(pair[:, 0] == pair[:, 1])
            put(archive, raw + ".bin", pair.astype("u1").tobytes())
        for index, prior in enumerate(original[:2]):
            nodes = prior["cell_ids"]
            actual = live[components[live[:, 0] // 12] == components[nodes[0]]] // 12
            neighbours_live = {k: [] for k in nodes}
            for a, b in actual:
                neighbours_live[a].append(int(b))
                neighbours_live[b].append(int(a))
            order = [min(k for k, v in neighbours_live.items() if len(v) == 1)]
            while len(order) < len(nodes):
                options = set(neighbours_live[order[-1]]) - set(order)
                assert len(options) == 1
                order.append(options.pop())
            assert len(order) == 19
            center = order[9]
            cross_cell = set(map(int, neighbours[center])) - set(order)
            assert len(cross_cell) == 1
            outer = cross_cell.pop()
            comp_ids = {components[center], components[outer]}
            members = np.flatnonzero(np.isin(components, list(comp_ids))).tolist()
            map_id = {k: i for i, k in enumerate(members)}
            crossing = next(
                (int(a), int(b))
                for a, b in gates
                if {a // 12, b // 12} == {center, outer}
            )
            assert anti[crossing[0] % 12, crossing[1] % 12]
            allowed = live[np.isin(components[live[:, 0] // 12], list(comp_ids))]
            selected = sorted([tuple(map(int, e)) for e in allowed] + [crossing])

            def address(p):
                return 12 * map_id[p // 12] + p % 12

            local_edges = [[address(a), address(b)] for a, b in selected]
            physical = {"cell_ids": members, "local_edges": local_edges}
            export_board(Path(scratch), physical, sector, (0, 5), archived=False)
            put(
                archive, f"board{index}.bin", (Path(scratch) / "board.bin").read_bytes()
            )
            summary["rooms"].append(
                {
                    "members": members,
                    "rail": order,
                    "launcher": map_id[center],
                    "collars": [map_id[order[i]] for i in (7, 11)],
                    "receivers": [map_id[order[i]] for i in (8, 10, 6, 12)]
                    + [map_id[outer]],
                    "transverse_ports": [address(a) for a in crossing],
                }
            )
        put(
            archive,
            "geometry.json",
            (
                json.dumps(summary, sort_keys=True, separators=(",", ":")) + "\n"
            ).encode(),
        )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--write", action="store_true")
    a = p.parse_args()
    with tempfile.TemporaryDirectory() as tmp:
        f = Path(tmp) / "geometry.zip"
        export(f)
        dest = HERE / f.name
        if a.write:
            dest.write_bytes(f.read_bytes())
        elif f.read_bytes() != dest.read_bytes():
            raise ValueError("Survey or board changed")
        print("Full reciprocal gateway and two-chamber survey", apparatus.digest(f))
