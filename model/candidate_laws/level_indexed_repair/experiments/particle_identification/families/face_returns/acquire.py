"""Release one work unit on the physical six-site ring for every opening."""

from dataclasses import replace
import gzip
from itertools import product
import json
from pathlib import Path
import runpy
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
lab = runpy.run_path(str(HERE.parents[1] / "joint/pair_line/ring/acquire.py"))
ring, rim, sphere = (lab[k] for k in ("RING", "RIM", "sphere"))


def survey(width, priority, first_lane=0):
    sites = (*ring, *rim)
    collar = set(sites)
    for _ in range(width):
        collar.update(v for u in tuple(collar) for v in sphere.chart(u))
    mesh = sphere.native_map(collar)
    physical = [2 * h + j for h in mesh.names for j in (0, 1)]
    ids = {u: i for i, u in enumerate(physical)}
    order = mesh.priority.copy() if priority else np.sort(mesh.near, axis=1)
    order[order == mesh.sink] = -1
    roster = {}
    for u in sites:
        i = ids[u]
        doors = list(sphere.chart(u))
        assert all(
            mesh.near[i, k] == (mesh.sink if sphere.drain(v // 2) else ids[v])
            for k, v in enumerate(doors)
        )
        roster[str(u)] = [doors, [physical[v] for v in order[i] if v >= 0]]
    src_ids = [ids[u] for u in ring]
    hand = np.zeros_like(mesh.hand)
    stock = np.zeros_like(mesh.stock)
    stock[src_ids] = 1
    mesh = replace(mesh, priority=order, stock=stock, mask=np.zeros_like(mesh.mask))
    blank = sphere.Settlement(replace(mesh, hand=hand)).advance()
    assert blank.settled and not (blank.credit + blank.debit).any()
    histories, codes = {}, []
    for opening in product(range(3), repeat=6):
        hand[src_ids] = opening
        row = []
        for start in src_ids[first_lane::2]:
            stock[start] += 1
            bank = sphere.Settlement(replace(mesh, hand=hand)).advance()
            assert bank.settled
            active = np.flatnonzero(bank.credit + bank.debit)
            assert set(physical[i] for i in active) <= set(sites)
            words = tuple(bank.words(ids[u]).tobytes().hex() for u in sites)
            row.append(histories.setdefault(words, len(histories)))
            stock[start] -= 1
        codes.append(row)
    return dict(roster=roster, books=list(histories), flights=codes, blank=[])


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    data = dict(ring=ring, rim=rim, priorities=[])
    for priority in (0, 1):
        small = survey(2, priority)
        assert small == survey(4, priority)
        data["priorities"].append(small)
    out = HERE / "books.json.gz"
    raw = json.dumps(data, separators=(",", ":"), sort_keys=True).encode()
    if sys.argv[1:] and not out.exists():
        with out.open("xb") as stream:
            stream.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(out.read_bytes()) == raw
    print("4374 one-grant releases and two quiet controls reproduce on both collars.")
