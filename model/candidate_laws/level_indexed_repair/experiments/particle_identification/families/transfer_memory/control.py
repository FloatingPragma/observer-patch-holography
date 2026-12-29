"""Acquire two continuing cycles on the physical ring without resetting receiver clocks."""

import gzip
import json
from dataclasses import replace
from pathlib import Path
import runpy
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
PI = HERE.parents[1]
LAB = runpy.run_path(
    str(PI / "photon/static_response/target_work/continuing/acquire.py")
)
RING_LAB, S, SERVICE = (LAB[k] for k in ("LAB", "S", "SERVICE"))


def acquire(width):
    archive = json.loads(
        gzip.decompress((PI / "photon/static_response/books.json.gz").read_bytes())
    )
    mesh, ids, _ = RING_LAB["apparatus"](width)
    sites = archive["sites"][:12]
    index = [ids[u] for u in sites]
    ring = index[:6]
    stock = np.zeros_like(mesh.stock)
    stock[ring] = 1
    hand = np.zeros_like(mesh.hand)
    hand[index] = archive["initial"]
    names = {i: u for u, i in ids.items()}
    chart = {
        str(u): [list(S.chart(u)), [names[int(v)] for v in mesh.priority[j] if v >= 0]]
        for u, j in zip(sites, index, strict=True)
    }
    assert all(chart[str(u)] == archive["chart"][str(u)] for u in sites)
    cold = S.Settlement(replace(mesh, stock=stock, hand=hand)).advance()
    assert cold.settled and not SERVICE["counts"](cold).any()
    cases = {}
    for source in (None, 0, 1):
        grants = {} if source is None else {ring[source]: 80}
        bank = S.reserve(cold, grants)
        rows = []
        for _ in range(80):
            before = SERVICE["counts"](bank)
            if source is not None:
                S.advance_reserved(bank, [ring[source]], limit=0)
            while ready := [j for j in ring if bank.stock[j] >= 2]:
                assert len(ready) == 1
                assert SERVICE["mounted"](bank, ready) == 0
            assert all(bank.stock[j] == 1 for j in ring)
            words = SERVICE["delta"](bank, before)
            assert set(map(int, words)) <= set(sites)
            rows.append(words)
        assert not bank.remaining
        cases["off" if source is None else str(source)] = rows
    return {"sites": sites, "chart": chart, "cases": cases}


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    result = acquire(3)
    assert result == acquire(6)
    raw = json.dumps(result, sort_keys=True, separators=(",", ":")).encode()
    out = HERE / "control.json.gz"
    if sys.argv[1:] and not out.exists():
        with out.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(out.read_bytes()) == raw
    print(
        "Two source sites and a blank; 80 continuing admissions per driven bank, both physical collars."
    )
