"""A paid outer clock, a simultaneous local mark, and their matched controls."""
from dataclasses import replace
from pathlib import Path
import gzip
import json
import runpy
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
LAB = runpy.run_path(str(HERE.parents[1] / "acquire.py"))
S, RING, RIM = (LAB[k] for k in ("sphere", "RING", "RIM"))
A, B, C = RING[:3]
E, W, X = 33358348, 33358361, 33358338
LEAD = (E, W, 33358366, 33358363, 33358356, 33358359, 33358354,
        32670733, 32670744, 32670723, RIM[0], A)
RETURN = (RIM[1], X, W)
DIVERT = (RIM[2], 33363973, X, W)
BRANCH = 33358363
BYPASS = (BRANCH, 33358346, 33358351, 33358344, 33363985, 33363990,
          33363987, 33363996, 33363973, X, W)


def acquire(width):
    cover = set(RING + RIM) | set(LEAD) | set(DIVERT) | set(RETURN) | set(BYPASS)
    for _ in range(width):
        cover |= {v for u in cover for v in S.chart(u)}
    mesh = S.native_map(cover)
    ids = {2*h+lane: 2*i+lane for i,h in enumerate(mesh.names) for lane in (0,1)}
    physical = {j: u for u, j in ids.items()}
    roster, cases = {}, {}
    def add_roster(u):
        row = (S.chart(u), tuple(physical[j] for j in mesh.priority[ids[u]] if j >= 0))
        assert roster.setdefault(u, row) == row

    for guide in ("return", "divert"):
        for test in ("original", "outer", "break", "source_off", "fake", "local", "local_off"):
            hand = np.zeros_like(mesh.hand)
            stock = np.zeros_like(mesh.stock)
            for i, u in enumerate(RING):
                dest = RING[(i + (1 if i % 3 < 2 else -1)) % 6]
                if guide == "divert" and u == C:
                    dest = RIM[2]
                hand[ids[u]] = S.chart(u).index(dest)
                stock[ids[u]] = 1
            use_outer = test in ("outer", "break", "fake", "source_off")
            if use_outer:
                for path in (BYPASS, LEAD, RETURN, DIVERT):
                    for u, v in zip(path, path[1:]):
                        stock[ids[u]] = 1
                        hand[ids[u]] = S.chart(u).index(v)
                if test == "break":
                    stock[ids[X]] = 0
                if test == "fake":
                    hand[ids[BRANCH]] = S.chart(BRANCH).index(BYPASS[1])
                if test == "source_off":
                    stock[ids[A]] = 0
                    stock[ids[32670725]] = 1
            if test in ("local", "local_off"):
                hand[ids[RIM[1]]] = S.chart(RIM[1]).index(B)
            cold = S.Settlement(replace(mesh, stock=stock, hand=hand)).advance()
            assert cold.settled and not (cold.credit + cold.debit).any()
            funds = [E] if use_outer else ([] if test == "local_off" else [A])
            if test in ("local", "local_off"):
                funds += [RIM[1], RIM[1]]
            grant = [ids[u] for u in funds]
            bank = S.reserve(cold, grant)
            S.advance_reserved(bank, grant, limit=0)
            frames, panels = [], {}

            def panel(key):
                panels[key] = LAB["PROBE"]["prices"](
                    bank, ids, (*RING, *RIM), roster, through_cost=True)

            if test == "original":
                panel("source")
            if test in ("original", "outer", "local"):
                panels["cold"] = LAB["PROBE"]["prices"](
                    cold, ids, (*RING, *RIM), roster, through_cost=True)
            for _ in range(128):
                if not use_outer and bank.debit[ids[B]] and test in ("local", "local_off"):
                    break
                if use_outer and bank.credit[ids[W]] == 2:
                    break
                if bank.settled:
                    break
                before = bank.credit + bank.debit
                bank.advance(limit=1)
                frame = {}
                for j in np.flatnonzero(bank.credit + bank.debit != before):
                    u = physical[int(j)]
                    add_roster(u)
                    frame[u] = bank.words(j)[before[j]:].tobytes().hex()
                if not frame:
                    continue
                frames.append(frame)
                if test == "outer" and A in frame and bank.debit[ids[A]] == 0:
                    panel("source")
                if test in ("original", "outer", "local"):
                    for n in (1, 2):
                        if B in frame and bank.credit[ids[B]] == n and (
                            not bank.debit[ids[B]] if n == 1 else
                            test != "local" and bank.debit[ids[B]] == 1
                        ):
                            panel(f"receipt{n}")
                    if C in frame and bank.credit[ids[C]] == 1 and bank.debit[ids[C]] == 0:
                        panel("issue")
                    if test == "local" and B in frame and not bank.debit[ids[B]]:
                        panel("mixed")
            else:
                raise AssertionError("Acquisition cut was not reached.")
            cases[f"{guide}/{test}"] = dict(
                funds=funds,
                residents=[physical[int(j)] for j in np.flatnonzero(stock)],
                aims={physical[int(j)]: int(hand[j]) for j in np.flatnonzero(stock)},
                frames=frames, panels=panels)
    return dict(ring=RING, rim=RIM, roster=roster, cases=cases)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates the missing archive.")
    rows = acquire(3)
    assert rows == acquire(6)
    raw = json.dumps(rows, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if sys.argv[1:] and not path.exists():
        with path.open("xb") as out:
            out.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print("Both paths, outer brackets and controls match on physical collars three and six.")
