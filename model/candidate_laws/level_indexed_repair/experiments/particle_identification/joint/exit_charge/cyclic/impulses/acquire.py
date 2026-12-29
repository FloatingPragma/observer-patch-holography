"""Run ordinary settled ring batches, then give each probe its own continuation."""

from dataclasses import replace
import gzip
import json
from pathlib import Path
import runpy
import sys

import numpy as np


HERE = Path(__file__).resolve().parent
OLD = runpy.run_path(str(HERE.parent / "acquire.py"))
LAB, RING, RIM = (OLD[k] for k in ("LAB", "RING", "RIM"))
MENU = ("", "A", "B", "AA", "BB", "AB", "BA", "AAA", "BBB", "C", "AC", "CA")
BATCH = {"A": (0, 0, 1, 3), "B": (0, 1, 1, 4), "C": (1, 1, 2, 4)}


def run(width, *, holdout=False):
    mesh, ids, stock = OLD["PARENT"]["apparatus"](width)
    address = {i: u for u, i in ids.items()}
    active = [ids[u] for u in RING]
    doors = [[(RING + RIM).index(v) for v in LAB.chart(u)] for u in RING]
    enrolled = [h for h in OLD["OLD"]["OPENINGS"] if OLD["OLD"]["rooted"](h, doors, -1)]
    roster, frames, index = {}, [], {}

    def pulse(before, positions):
        start = before.debit + before.credit
        grants = [active[i] for i in positions]
        bank = LAB.reserve(before, grants)
        LAB.advance_reserved(bank, grants)
        assert bank.settled
        frame = {}
        for j in np.flatnonzero(start != bank.debit + bank.credit):
            u = address[j]
            if u not in roster:
                outgoing = list(LAB.chart(u))
                incoming = [address[k] for k in bank.priority[j] if k >= 0]
                assert set(incoming) == {v for v in outgoing if not LAB.drain(v // 2)}
                assert [mesh.sink if LAB.drain(v // 2) else ids[v] for v in outgoing] == list(bank.near[j])
                roster[u] = [outgoing, incoming]
            frame[u] = bank.words(j)[start[j]:].tobytes().hex()
        key = tuple(sorted(frame.items()))
        if key not in index:
            index[key] = len(frames)
            frames.append(frame)
        return bank, index[key]

    rows = []
    for serial, h in enumerate(enrolled):
        rotation = (1 + serial % 5) if holdout else 0
        for offset in ((2,) if holdout else (1, 0)):
            hands = mesh.hand.copy()
            hands[active] = h
            for u, v in zip(RING, RIM, strict=True):
                hands[ids[v]] = (LAB.chart(v).index(u) + offset) % 3
            cold = LAB.Settlement(replace(mesh, hand=hands, stock=stock)).advance()
            assert cold.settled and not (cold.debit + cold.credit).any()
            # A common prefix is a single preparation. No probe continues another arm.
            states, science, trials = {"": cold}, {}, {}
            for arm in MENU:
                if arm:
                    ports = [(i + rotation) % 6 for i in BATCH[arm[-1]]]
                    states[arm], science[arm] = pulse(states[arm[:-1]], ports)
                trials[arm] = []
                for i in range(6):
                    first, one = pulse(states[arm], [i])
                    _, two = pulse(first, [i])
                    trials[arm].append([one, two])
            rows.append([rotation if holdout else offset == 0, science, trials])
    return dict(ring=RING, rim=RIM, roster=roster, frames=frames, rows=rows)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"], ["--holdout"], ["--holdout", "--record"]):
        raise SystemExit("Use --holdout for the second enrollment, --record to create a missing archive.")
    followup = "--holdout" in sys.argv
    data = run(5, holdout=followup)
    assert data == run(8, holdout=followup)
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    archive = HERE / ("second.json.gz" if followup else "books.json.gz")
    if "--record" in sys.argv and not archive.exists():
        archive.write_bytes(gzip.compress(raw, mtime=0))
    assert gzip.decompress(archive.read_bytes()) == raw
    print(len(data["rows"]), "openings with rim choice.", len(data["frames"]), "distinct frames.")
