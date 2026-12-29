"""Take both native timer races, stopping on W's first receipt visit."""

from dataclasses import replace
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
SRC = run_path(str(HERE.parent / "acquire.py"))
G = run_path(str(HERE / "guides.py"))
PILOT, SIDE = G["PILOT"], G["SIDE"]
W, V, K, B, J = PILOT
LAB, X, D, N, SCIENCE, peers, mount = (
    SRC[k] for k in ("LAB", "X", "D", "N", "SCIENCE", "peers", "mount")
)


def shot(width, sense, length, source, mode, priority, receipts=1):
    timer = G[f"T{length}"]
    opening, ids, starts = mount(width, sense, "flight", "V-first")
    stock, hand, order = (
        opening.stock.copy(),
        opening.hand.copy(),
        opening.priority.copy(),
    )
    for route in (SCIENCE, PILOT, timer):
        for u, v in zip(route[1:], route[2:]):
            assert opening.active[ids[u]] and opening.active[ids[v]]
            stock[ids[u]] = 1
            hand[ids[u]] = peers(u).index(v)

    def face(u, v):
        hand[ids[u]] = peers(u).index(v)

    # Timer inlet H makes two issues; the enrolled opening is its first door.
    H = timer[1]
    assert peers(H)[(peers(H).index(timer[2]) + 1) % 3] == W
    face(H, timer[2])
    face(W, V if mode == "pilot" else H)
    face(J, X if source in ("mirror", "miss") else B)
    face(X, J)
    face(D, N if source == "miss" else X)
    stock[ids[J]], stock[ids[X]], stock[ids[W]] = 1, 0, 1
    if source == "side":
        face(K, SIDE)
        face(SIDE, K)
        stock[ids[SIDE]] = 1
    if source == "blocked":
        stock[ids[K]] = 0
    if priority:
        order[ids[W]] = order[ids[W], ::-1].copy()
    cold = LAB["SP"]["Settlement"](
        replace(opening, stock=stock, hand=hand, priority=order)
    ).advance()
    assert cold.settled and not LAB["book"](cold) and not opening.mask.any()
    optical = [ids[u] for u in starts]
    budget = {"both": 2, "pilot": 1, "timer": 1, "dark": 0}[mode]
    grant = [ids[W]] * budget
    bank = LAB["reserve"](cold, optical + grant)
    LAB["admit"](bank, optical)
    key = f"{sense}/" + ("diverted" if source == "miss" else "caught")
    assert {str(u): s for u, s in LAB["book"](bank).items()} == SRC["history"][key]
    assert set(SRC["history"][key]).isdisjoint(
        map(str, set(PILOT) | set(timer) | set(SCIENCE) | {SIDE})
    )
    initial = {str(u): bank.words(ids[u]).tobytes().hex() for u in (J, X, W)}
    LAB["admit"](bank, grant, limit=0)
    logs = {}
    names = {i: u for u, i in ids.items()}
    names[opening.sink] = names[-1] = None
    for step in range(26):
        if bank.settled or bank.credit[ids[W]] >= receipts:
            break
        n = bank.credit + bank.debit
        bank.advance(limit=1)
        m = bank.credit + bank.debit
        for i in np.flatnonzero(m != n):
            logs.setdefault(names[i], []).append(
                [step, bank.words(i)[n[i] :].tobytes().hex()]
            )
    assert bank.settled or bank.credit[ids[W]] >= receipts
    charts = {
        u: [[names[i] for i in a[ids[u]]] for a in (opening.near, order)] for u in logs
    }
    return {"optical": key, "initial": initial, "charts": charts, "words": logs}


def take(width):
    rows = {}
    for sense in (-1, 1):
        for length in (16, 18):
            cases = [
                (src, "both", priority)
                for src in ("direct", "mirror", "side")
                for priority in (0, 1)
            ]
            if length == 16:
                cases += [
                    (src, "pilot", 0)
                    for src in ("direct", "mirror", "side", "miss", "blocked")
                ]
                cases += [
                    ("direct", "timer", 0),
                    ("direct", "dark", 0),
                    ("miss", "both", 0),
                    ("blocked", "both", 0),
                ]
            for src, mode, priority in cases:
                key = f"{sense}/{length}/{src}/{mode}/{priority}"
                rows[key] = shot(width, sense, length, src, mode, priority)
        print("Native radar collar", width, "sense", sense, flush=True)
    return rows


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")

    def records(width):
        return json.dumps(take(width), sort_keys=True, separators=(",", ":")).encode()

    raw = records(8)
    assert records(9) == raw
    path = HERE / "books.json.gz"
    if sys.argv[1:] and not path.exists():
        with path.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
