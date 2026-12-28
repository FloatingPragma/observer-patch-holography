"""Acquire an isolated six-cycle, the matched quiet arm and perturbed controls."""

from dataclasses import replace
import gzip
import json
from pathlib import Path
import runpy
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
PRIOR = HERE.parents[1] / "recurring_charge"
lab = runpy.run_path(str(PRIOR / "acquire.py"))
sphere, counts, delta = (lab[k] for k in ("sphere", "counts", "delta"))
RING = (32670721, 33358336, 33363969, 33360896, 32674305, 32676864)
RIM = tuple(next(v for v in sphere.chart(u) if v not in RING) for u in RING)
MODES = ("quiet", "turn", "holes", "no_holes", "missing", "changed")


def flight(bank):
    frames = []
    while not bank.settled:
        before = counts(bank)
        bank.advance(limit=1)
        if f := delta(bank, before):
            frames.append(f)
    return frames


def trial(bare, ids, mode, reporters):
    hand = np.zeros_like(bare.a.hand)
    stock = np.zeros_like(bare.a.stock)
    for u, v in zip(RING, RIM, strict=True):
        outward = sphere.chart(u).index(v)
        hand[ids[u]] = (outward + int(mode != "changed" or u != RING[1])) % 3
        hand[ids[v]] = sphere.chart(v).index(u)
        stock[ids[u]] = 1
    cold = sphere.Settlement(replace(bare.a, stock=stock, hand=hand)).advance()
    assert cold.settled and not counts(cold).any()
    grants = {
        "quiet": RIM,
        "turn": RING,
        "holes": (),
        "no_holes": RING + RIM,
        "missing": tuple(u for u in RING if u != RING[1]),
        "changed": RING,
    }[mode]
    funds = [ids[u] for u in grants]
    bank = sphere.reserve(cold, funds)
    sphere.advance_reserved(bank, funds, limit=0)

    def panel():
        return dict(
            assay=lab["inventory"](bank, ids, reporters),
            prices=[lab["challenge"](bank, ids, u) for u in RING + RIM],
        )

    admission = panel()
    science = flight(bank)
    cleared = panel()
    probe = sphere.reserve(bank, [ids[RING[0]]])
    sphere.advance_reserved(probe, [ids[RING[0]]], limit=0)
    return dict(
        grants=grants,
        admission=admission,
        science=science,
        cleared=cleared,
        nextLane=int(bank.progress[0]) % 2,
        probe=flight(probe),
    )


def run(width):
    with gzip.open(PRIOR / "books.json.gz") as stream:
        header = json.load(stream)
    rosters = []
    cases = {}
    for priority in (0, 1):
        bare, ids, roster = lab["apparatus"](
            width, priority, False, header["reporters"]
        )
        # Controls and the fresh pulse may step outside the twelve-site apparatus.
        # Include every physical neighbour of the twelve sample price stations.
        names = {i: u for u, i in ids.items()}
        active = set(RING + RIM) | {v for z in RING + RIM for v in sphere.chart(z)}
        for u in sorted(active):
            if sphere.drain(u // 2):
                continue
            sides = list(sphere.chart(u))
            payers = [names[int(i)] for i in bare.priority[ids[u]] if i >= 0]
            assert set(payers) == {v for v in sides if not sphere.drain(v // 2)}
            assert roster.setdefault(str(u), [sides, payers]) == [sides, payers]
            for side, v in enumerate(sides):
                expected = bare.a.sink if sphere.drain(v // 2) else ids[v]
                assert bare.near[ids[u], side] == expected
        rosters.append(roster)
        for mode in MODES:
            cases[f"{priority}/{mode}"] = trial(bare, ids, mode, header["reporters"])
    return dict(ring=RING, rim=RIM, rosters=rosters, cases=cases)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. Use --record to create a missing archive.")
    data = run(5)
    assert data == run(9)
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as out:
            out.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print("12 experiments and their work probes agree on both physical collars.")
