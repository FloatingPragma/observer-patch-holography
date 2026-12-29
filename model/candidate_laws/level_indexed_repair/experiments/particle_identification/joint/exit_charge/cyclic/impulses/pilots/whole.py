"""Reacquire all enrolled whole-sphere flights, including the dark controls."""

from dataclasses import replace
from pathlib import Path
import gzip
import json
import runpy
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
LAB = runpy.run_path(str(HERE.parents[1] / "levels/acquire.py"))
TEST = runpy.run_path(str(HERE / "transfer.py"))


def run(level):
    graph, _, rings = TEST["LEVELS"]["fixtures"](level)
    meshes = [LAB["prepare"](level, placement=1, stock=1, reverse_priority=b) for b in (False, True)]
    for reverse, mesh in enumerate(meshes):
        assert set(np.flatnonzero(mesh.active)) == graph.keys()
        for u, row in graph.items():
            assert list(mesh.near[u]) == [v if v in graph else mesh.sink for v in row]
            assert [v for v in mesh.priority[u] if v >= 0] == sorted(
                (v for v in row if v in graph), reverse=bool(reverse))
    data = {}
    for (j, i, flip), mount in TEST["placements"](graph, rings):
        key = f"{j}/{i}/{flip}"
        if any(u not in graph for u in mount[-2:]):
            data[key] = None
            continue
        mesh = meshes[flip]
        data[key] = []
        for arm in TEST["TRIALS"]:
            amounts, fixed = TEST["opening"](graph, mount, arm)
            hand = (np.arange(mesh.sink+1, dtype=np.int32) + j + i//3 + flip) % 3
            stock = np.zeros_like(mesh.stock)
            for u, d in fixed.items():
                hand[u] = d
            for u, n in amounts.items():
                stock[u] = n
            bank = LAB["Settlement"](replace(
                mesh, stock=stock, hand=hand, mask=np.zeros_like(mesh.mask)
            )).advance()
            assert bank.settled
            frame = {int(u): bank.words(u).tobytes().hex()
                     for u in np.flatnonzero(bank.credit + bank.debit)}
            data[key].append(frame)
    return data


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    data = {n: run(n) for n in (1, 2)}
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    file = HERE / "whole.json.gz"
    if sys.argv[1:] and not file.exists():
        with file.open("xb") as target:
            target.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(file.read_bytes()) == raw
    print("Both complete-sphere series agree.")
