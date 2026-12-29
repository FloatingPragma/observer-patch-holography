"""Measure the native sign inventory and work on matched copies of odd starts."""

from dataclasses import replace
import gzip
import json
from pathlib import Path
import runpy
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
PI = HERE.parents[2]
fixture = runpy.run_path(str(PI / "joint/pair_line/ring/acquire.py"))
RING, RIM, lab = (fixture[k] for k in ("RING", "RIM", "lab"))
sphere, counts, delta, inventory = (
    lab[k] for k in ("sphere", "counts", "delta", "inventory")
)
price = runpy.run_path(str(PI / "joint/pair_line/acquire.py"))["prices"]
OPENINGS = ("000000", "222222", "020202", "202020", "111111")


def exposure(bare, ids, reporters, opening):
    stock = np.zeros_like(bare.a.stock)
    hand = np.zeros_like(bare.a.hand)
    for j, k in zip(RING, opening, strict=True):
        stock[ids[j]] = 1
        hand[ids[j]] = int(k)
    bare = sphere.Settlement(
        replace(bare.a, stock=stock, hand=hand, mask=np.zeros_like(bare.a.mask))
    ).advance()
    assert bare.settled and not counts(bare).any()

    def panel(bank):
        return {
            "doors": inventory(bank, ids, reporters),
            "work": price(bank, ids, RING + RIM),
        }

    before = panel(bare)
    assert bare.advance().settled and not counts(bare).any() and panel(bare) == before
    cases = {}
    for source in RING[1::2]:
        grants = [ids[source]]
        bank = sphere.reserve(bare, grants)
        sphere.advance_reserved(bank, grants, limit=0)
        cuts = {"0": panel(bank)}
        frames = []
        while not bank.settled:
            first = counts(bank)
            bank.advance(limit=1)
            if paid := delta(bank, first):
                frames.append(paid)
                if len(frames) in (1, 2, 4):
                    cuts[str(len(frames))] = panel(bank)
        cuts[str(len(frames))] = panel(bank)
        cases[str(source)] = dict(admissions=[source], frames=frames, cuts=cuts)
    return dict(blank=before, cases=cases)


def run(width):
    with gzip.open(PI / "joint/recurring_charge/books.json.gz", "rt") as stream:
        ref = json.load(stream)
    sites = set(ref["reporters"]) | set(RING + RIM)
    runs = []
    for priority in (0, 1):
        bare, ids, roster = lab["apparatus"](width, priority, False, sites)
        rows = {a: exposure(bare, ids, ref["reporters"], a) for a in OPENINGS}
        runs.append(dict(roster=roster, rows=rows))
    return dict(ring=RING, rim=RIM, runs=runs)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions; --record creates a missing archive.")
    data = run(5)
    assert data == run(9)
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if sys.argv[1:] and not path.exists():
        with path.open("xb") as out:
            out.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print(
        "30 launches, 10 matched quiet openings. All books and challenges agree on both collars."
    )
