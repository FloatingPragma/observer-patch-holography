"""Reacquire all ring shots on the uncut 80-home Level 1 sphere."""

from dataclasses import replace
from pathlib import Path
import gzip
import json
import runpy
import sys
import numpy as np

HERE = Path(__file__).resolve().parent
check = runpy.run_path(str(HERE / "read.py"))
sys.path.insert(0, str(check["PARTICLES"].parents[1]))
from engine import Settlement, prepare  # noqa: E402


def run():
    chart, ring, rim, shifts, _ = check["mounting"]()
    mesh = prepare(1, placement=1, stock=1)
    assert mesh.sink == 160
    sites = ring + rim
    roster = {}
    for u in sites:
        assert tuple(mesh.near[u]) == chart[u]
        roster[u] = [chart[u], [int(v) for v in mesh.priority[u] if v >= 0]]
    cases = {}
    for i, donor in enumerate(ring):
        stock = np.zeros_like(mesh.stock)
        stock[list(ring)] = 1
        stock[donor] += 1
        rows = []
        for h in check["OPENINGS"]:
            hand = np.zeros_like(mesh.hand)
            hand[list(ring)] = [(s + d) % 3 for s, d in zip(h, shifts)]
            bank = Settlement(
                replace(mesh, stock=stock, hand=hand, mask=np.zeros_like(mesh.mask))
            ).advance()
            assert bank.settled and not bank.debit[list(rim)].any()
            notes = [bank.words(u).tobytes().hex() for u in sites]
            assert sum(len(s) // 2 for s in notes) == int(
                (bank.credit + bank.debit).sum()
            )
            rows.append(notes)
        cases[i] = rows
    return dict(ring=ring, rim=rim, charts=roster, cases=cases)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    raw = json.dumps(run(), sort_keys=True, separators=(",", ":")).encode()
    p = HERE / "books.json.gz"
    if sys.argv[1:] and not p.exists():
        with p.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(p.read_bytes()) == raw
    print("All complete Level 1 scientific books verified.")
