"""Collect every paid science ticket for the two hidden-vacancy placements."""

from dataclasses import replace
import gzip
from itertools import product
import json
from pathlib import Path
import runpy
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
ring_lab = runpy.run_path(str(HERE.parents[1] / "joint/pair_line/ring/acquire.py"))
sphere, RING, RIM = (ring_lab[k] for k in ("sphere", "RING", "RIM"))
SITES = (*RING, *RIM)


def run(width, placements):
    cover = set(SITES)
    for _ in range(width):
        cover |= {v for u in cover for v in sphere.chart(u)}
    mesh = sphere.native_map(cover)
    ids = {
        2 * h + lane: 2 * i + lane for i, h in enumerate(mesh.names) for lane in (0, 1)
    }
    rows = {}
    for u in SITES:
        i = ids[u]
        doors = sphere.chart(u)
        assert all(
            mesh.near[i, k] == (mesh.sink if sphere.drain(v // 2) else ids[v])
            for k, v in enumerate(doors)
        )
        slots = [
            next(v for v in doors if ids[v] == j) for j in mesh.priority[i] if j >= 0
        ]
        rows[u] = [doors, slots]
    sites = [ids[u] for u in SITES]
    result = {}
    for target, launches in placements.items():
        for launch in launches:
            stock = np.zeros_like(mesh.stock)
            stock[sites[:6]] = 1
            if target >= 0:
                stock[sites[target]] = 0
            no_source = sphere.Settlement(replace(mesh, stock=stock)).advance()
            assert no_source.settled and not len(no_source.tape)
            stock[sites[launch]] += 1
            hand = np.zeros_like(mesh.hand)
            cases = []
            for opening in product(range(3), repeat=6):
                hand[sites[:6]] = opening
                bank = sphere.Settlement(
                    replace(mesh, stock=stock, hand=hand)
                ).advance()
                assert bank.settled and not bank.debit[sites[6:]].any()
                books = [bank.words(i).tobytes().hex() for i in sites]
                assert sum(len(b) // 2 for b in books) == len(bank.tape)
                cases.append(books)
            result[f"{target}/{launch}"] = cases
    return dict(ring=RING, rim=RIM, charts=rows, cases=result, dark=[])


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit(
            "Use --record only to create missing archives, with assertions enabled."
        )
    groups = (
        ("books", {-1: range(6), 1: (0, 3), 5: (0, 3)}),
        ("signs", {2: (1, 4), 3: (2, 5)}),
    )
    for name, placements in groups:
        data = run(2, placements)
        assert data == run(5, placements)
        raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
        archive = HERE / f"{name}.json.gz"
        if sys.argv[1:] and not archive.exists():
            with archive.open("xb") as out:
                out.write(gzip.compress(raw, mtime=0))
        assert gzip.decompress(archive.read_bytes()) == raw
    print(
        "10,206 paid probe openings and source-off controls reproduce on both physical collars."
    )
