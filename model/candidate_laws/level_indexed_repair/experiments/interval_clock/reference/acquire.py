"""Two grants in both orders on a whole Level 1 screen, with one resident absent."""

from dataclasses import replace
import gzip
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
import runpy
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
LAW = HERE.parents[2]
sys.path.insert(0, str(LAW.parents[2]))
from model.candidate_laws.level_indexed_repair import (
    VERSION, Settlement, advance_reserved, prepare, reserve,
)

LEVELS = LAW / "experiments/particle_identification/joint/exit_charge/cyclic/levels"


def exposure(base, senders, reverse):
    bank = reserve(base, senders)
    frames = []
    for payer in senders:
        first = bank.credit + bank.debit
        advance_reserved(bank, [payer], reverse=reverse)
        assert bank.settled
        frames.append([[int(u), bank.words(u)[first[u]:].tobytes().hex()]
                       for u in np.flatnonzero(first != bank.credit + bank.debit)])
    assert not bank.remaining
    return frames


def acquire(reverse):
    chart, ring, rim, _, _ = runpy.run_path(str(LEVELS / "read.py"))["mounting"]()
    mesh = prepare(1, placement=1, seed=1477, stock=1)
    assert mesh.sink == 160
    assert all(tuple(mesh.near[u]) == chart[u] for u in ring + rim)
    blank = np.zeros_like(mesh.stock)
    idle = replace(mesh, mask=np.zeros_like(mesh.mask))
    rows = {}
    starts = sha256()
    for a in range(6):
        stock = blank.copy()
        stock[list(ring)] = 1
        stock[ring[(a+1) % 6]] = 0
        z, x = ring[a], ring[a-3]
        shots = []
        for doors in product(range(3), repeat=6):
            hand = np.zeros_like(mesh.hand)
            hand[list(ring)] = doors
            base = Settlement(replace(idle, stock=stock, hand=hand)).advance(reverse=reverse)
            assert base.settled and not (base.debit + base.credit).any()
            starts.update(stock.tobytes())
            starts.update(hand.tobytes())
            shots.append([exposure(base, pair, reverse) for pair in ((z, x), (x, z))])
        rows[a] = shots
    roster = {int(u): [mesh.near[u].tolist(), mesh.priority[u].tolist()]
              for u in np.flatnonzero(mesh.active)}
    return dict(law=VERSION, level=1, placement=1, seed=1477, ring=ring, rim=rim,
                roster=roster, openings=starts.hexdigest(), shots=rows)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"], ["--reverse"]):
        raise SystemExit("Enable assertions. Use --record only for a new archive.")
    data = acquire("--reverse" in sys.argv)
    raw = json.dumps(data, separators=(",", ":"), sort_keys=True).encode()
    file = HERE / "books.json.gz"
    if "--record" in sys.argv:
        with file.open("xb") as out:
            out.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(file.read_bytes()) == raw
    print(len(data["shots"]), data["openings"], sha256(raw).hexdigest())
