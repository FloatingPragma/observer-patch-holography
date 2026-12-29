"""Acquire one released unit, the two six-contact itineraries and seven independent face measurements."""

from dataclasses import replace
from itertools import pairwise
from pathlib import Path
from runpy import run_path
import gzip
import json
import sys
import numpy as np

HERE = Path(__file__).resolve().parent
C = run_path(str(HERE.parent / "capture.py"))
PEERS = run_path(str(HERE.parent / "read.py"))["OLD"]["PEERS"]
RING = (1631, 1626, 1611, 1614, 1613, 1624)
ECHO = (1631, 1626, 1621, 1622)
P, E, W = 1628, 1631, 385
S, TARGET = 158, 1640
PILOTS = (192, 32, 390)


def surrounding(u, v):
    face = [u, v]
    while True:
        near = PEERS(face[-1])
        nxt = near[(near.index(face[-2]) + 1) % 3]
        if nxt == u:
            assert len(face) == 6
            return tuple(face)
        assert nxt not in face
        face.append(nxt)


def take():
    faces = [RING] + [surrounding(v, u) for u, v in pairwise((*RING, E))]
    panel = sorted(set().union(*faces))
    op = C["BASE"]["prepare"](202)
    ids = {2 * h + i: 2 * j + i for j, h in enumerate(op.names) for i in (0, 1)}
    assert op.sources[0] == ids[S]

    def name(j):
        return 2 * op.names[j // 2] + int(j) % 2

    for u in panel:
        assert list(map(name, op.near[ids[u]])) == PEERS(u)
    route = (158, 155, *C["FACES"][0][:4], *C["LEADS"][0][1:], *C["OUTPUTS"][1])
    rows = {}
    for mode in ("loop", "echo"):
        # Fix both ordinary terminal jobs and the remote pilot doors.
        hand = op.hand.copy()
        for u, v in [
            *pairwise(route),
            *zip(C["TARGET"], C["WATCH"]),
            *zip(PILOTS, (W,) * 3),
            (1582, 1577),
            (W, 390),
            (P, E),
        ]:
            hand[ids[u]] = PEERS(u).index(v)
        extra = (*RING, E) if mode == "loop" else (*ECHO, *ECHO[-2::-1])
        # Only preset a station's FIRST issue, leaving its next door to native service.
        programmed = set()
        for u, v in pairwise(extra):
            if u not in programmed:
                hand[ids[u]] = PEERS(u).index(v)
                programmed.add(u)
        parked = op.active.astype(np.int32)
        for u in (*C["TARGET"], *C["WATCH"], 215):
            parked[ids[u]] = 0
        for on in (0, 1):
            bank = C["BASE"]["Settlement"](
                replace(op, stock=parked.copy(), hand=hand.copy())
            )
            bank = C["reserve"](bank, [ids[S]] * on + [ids[u] for u in PILOTS])
            words = {}
            cuts = {}
            prior = np.zeros_like(bank.credit)

            def snap(cut):
                funds = [ids[u] for u in panel for _ in range(2)]
                child = C["reserve"](bank, funds)
                C["admit"](child, funds, limit=0)
                paid = [C["BASE"]["pay"](child, ids[u]) for u in panel]
                assert all(paid)
                cuts[cut] = [int(bank.debit.sum()), paid]

            def tick():
                nonlocal prior
                bank.advance(limit=1)
                now = bank.credit + bank.debit
                for j in np.flatnonzero(now != prior):
                    words.setdefault(str(name(j)), []).append(
                        [
                            int(bank.progress[0]),
                            bank.words(j)[prior[j] : now[j]].tobytes().hex(),
                        ]
                    )
                prior = now

            C["admit"](bank, [ids[S]] * on, limit=0)
            snap("opening")
            while not bank.settled:
                tick()
                if on:
                    for n, k in ((1, "entry"), (2, "return")):
                        if k not in cuts and bank.credit[ids[E]] == n:
                            snap(k)
            snap("clear")
            child = C["reserve"](bank, [ids[TARGET], ids[1582]])
            C["admit"](child, [ids[TARGET], ids[1582]], limit=0)
            job = C["BASE"]["pay"](child, ids[TARGET])
            close = C["BASE"]["pay"](child, ids[1582])
            if close is not None and int(close[1]) != 1577:
                raise ValueError("Incorrect witness pilot mounting")
            assert close
            for t, u in enumerate(PILOTS, 1):
                C["admit"](bank, [ids[u]], limit=0)
                for _ in range(6):
                    tick()
                    if bank.credit[ids[W]] == t:
                        break
                assert bank.credit[ids[W]] == t
                snap(f"clock{t}")
                if t < 3:
                    while not bank.settled:
                        tick()
            rows[f"{mode}/{on}"] = dict(words=words, cuts=cuts, job=job, close=close)
    return rows


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record writes a missing archive.")
    raw = json.dumps(take(), sort_keys=True, separators=(",", ":")).encode()
    f = HERE / "books.json.gz"
    if sys.argv[1:] and not f.exists():
        with f.open("xb") as out:
            out.write(gzip.compress(raw, mtime=0))
    assert raw == gzip.decompress(f.read_bytes())
    print("Four native releases or matched blanks and every face assay reproduced.")
