"""Find the exceptional cells and follow every incident material path on the USB sphere."""

import argparse
import hashlib
import json
from pathlib import Path
import sys
import tempfile
from zipfile import ZipFile

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from refinements import DEFAULT  # noqa: E402
from survey import put, export_board  # noqa: E402
from model.experiments.mamenas_visser_formation.reader import peer  # noqa: E402

DESIGN = "367c4bf3256615c9a731e348f827d451fe0d6208f6fdbbe78297251ff295afa4"


class FirstSector:
    """Supply exactly the requested 12-port quiet backgrounds without a full large array."""

    def reshape(self, *_):
        return self

    def __getitem__(self, ids):
        return np.zeros((len(ids), 12), np.uint8)


def run(folder, out):
    if hashlib.sha256((HERE / "JUNCTIONS.md").read_bytes()).hexdigest() != DESIGN:
        raise ValueError("Changed natural splitter experiment")
    with ZipFile(HERE / "geometry.zip") as z:
        genus = json.loads(z.read("geometry.json"))
    anti = genus["antipode"]
    original = json.loads((HERE / "refinement-counts.json").read_bytes())["files"][
        "L12.gates"
    ]
    use = np.array(
        [
            int((x & 15) < 12 and x >> 4 < 12 and anti[x & 15] != x >> 4)
            for x in range(256)
        ],
        np.uint8,
    )
    path = folder / "L12.gates"
    cfg = json.loads((folder / "protocol.json").read_bytes())
    addr = []
    sha = hashlib.sha256()
    with path.open("rb") as f:
        start = 0
        while block := f.read(3 * 2**20):
            sha.update(block)
            m = np.frombuffer(block, np.uint8).reshape(-1, 3)
            chosen = use[m[:, 0]] & use[m[:, 1]] & use[m[:, 2]]
            addr.extend((start + np.flatnonzero(chosen)).tolist())
            start += len(m)
    if sha.hexdigest() != original["archive_sha256"] or len(addr) != 2:
        raise ValueError("branch origin verification")
    gates = np.memmap(path, np.uint8, "r").reshape(-1, 3)

    def reach(c):
        result = []
        for k, byte in enumerate(gates[c]):
            p = int(byte) & 15
            q = int(byte) >> 4
            v, back = peer(cfg, 12, c, k)
            if int(gates[v, back]) != (p << 4) + q:
                raise ValueError("nonreciprocal holder")
            result.append((p, q, v, back, k))
        return result

    data = {
        "design_sha256": DESIGN,
        "source_sha256": sha.hexdigest(),
        "exceptional_addresses": addr,
        "rooms": [],
        "hand_lines": genus["hand_lines"],
        "reference_gaps": genus["reference_gaps"],
    }
    with ZipFile(out, "w") as bundle, tempfile.TemporaryDirectory() as scratch:
        for j, center in enumerate(addr):
            support = {center}
            pending = [center]
            edges = set()
            incidence = {}
            while pending:
                u = pending.pop()
                neigh = reach(u)
                incidence[str(u)] = neigh
                for p, q, v, _, _ in neigh:
                    if anti[p] == q:
                        continue
                    edges.add(
                        (12 * u + p, 12 * v + q) if u < v else (12 * v + q, 12 * u + p)
                    )
                    if v not in support:
                        support.add(v)
                        pending.append(v)
            ids = sorted(support)
            index = {v: i for i, v in enumerate(ids)}

            def compact(p):
                return 12 * index[p // 12] + p % 12

            local = [[compact(a), compact(b)] for a, b in sorted(edges)]
            spokes = [index[v] for _, _, v, _, _ in reach(center)]
            physical = {"cell_ids": ids, "local_edges": local}
            export_board(Path(scratch), physical, FirstSector(), (0, 5), archived=False)
            put(bundle, f"board{j}.bin", (Path(scratch) / "board.bin").read_bytes())
            data["rooms"].append(
                {
                    "center": center,
                    "members": ids,
                    "junction": index[center],
                    "spokes": spokes,
                    "local_edges": local,
                    "complete_incidence": incidence,
                }
            )
            print(
                "Connected Y",
                center,
                "cells",
                len(ids),
                "edges",
                len(local),
                "spokes",
                [ids[i] for i in spokes],
                flush=True,
            )
        put(
            bundle,
            "survey.json",
            (json.dumps(data, sort_keys=True, separators=(",", ":")) + "\n").encode(),
        )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--archive", type=Path, default=DEFAULT)
    p.add_argument("--write", action="store_true")
    a = p.parse_args()
    with tempfile.TemporaryDirectory() as t:
        f = Path(t) / "junctions.zip"
        run(a.archive, f)
        dest = HERE / f.name
        if a.write:
            dest.write_bytes(f.read_bytes())
        elif f.read_bytes() != dest.read_bytes():
            raise ValueError("Different geometry")
