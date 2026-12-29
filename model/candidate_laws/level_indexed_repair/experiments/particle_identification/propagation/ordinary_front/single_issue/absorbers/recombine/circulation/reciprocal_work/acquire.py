"""Buy two turns at each of 24 stations before and after a free closed payment walk."""

import gzip
import json
import sys
from dataclasses import replace
from itertools import pairwise
from pathlib import Path
from runpy import run_path

import numpy as np

HERE = Path(__file__).resolve().parent
OLD = run_path(str(HERE.parent / "capture.py"))
C = OLD["C"]
PEERS = OLD["PEERS"]
CENTRE = OLD["RING"]
FACES = [CENTRE] + [OLD["surrounding"](v, u) for u, v in pairwise((*CENTRE, CENTRE[0]))]
PANEL = sorted(set().union(*FACES))


def price(bank, index):
    # Same-parity sellers do not receive any of the other sellers' payments.
    out = {}
    for parity in (0, 1):
        sellers = [u for u in PANEL if u % 2 == parity]
        child = C["reserve"](bank, {index[u]: 7 for u in sellers})
        for u in sellers:
            tickets = []
            for _ in range(6):
                job = C["BASE"]["pay"](child, index[u])
                missing = 0
                while job is None:
                    missing += 1
                    assert missing <= 2
                    C["admit"](child, [index[u]], limit=0)
                    job = C["BASE"]["pay"](child, index[u])
                assert job is not None and int(job[1]) % 2 != parity
                tickets.append([missing, job])
            out[str(u)] = tickets
    return out


def take():
    op = C["BASE"]["prepare"](202)
    index = {2 * h + i: 2 * j + i for j, h in enumerate(op.names) for i in (0, 1)}

    def name(j):
        return int(op.names[j // 2]) * 2 + j % 2

    access = sorted(set(PANEL).union(*(PEERS(u) for u in PANEL)))
    roster = {
        str(u): [[name(int(i)) for i in a[index[u]]] for a in (op.near, op.priority)]
        for u in access
    }
    assert all(roster[str(u)][0] == PEERS(u) for u in PANEL)
    walks = {}
    for i, f in enumerate(FACES):
        walks[f"face{i}+"] = (*f, f[0])
        walks[f"face{i}-"] = (f[0], *f[:0:-1], f[0])
    # The outer boundary of the central and first neighbouring hexagons.
    walks["pair+"] = (*CENTRE[1:], CENTRE[0], *FACES[1][2:], CENTRE[1])
    walks["pair-"] = walks["pair+"][::-1]
    path = OLD["ECHO"]
    walks["echo"] = (*path, *path[-2::-1])
    walks["dark"] = (CENTRE[0],)
    # Same vacant catcher in all of these independent releases.
    catch = next(u for u in PEERS(CENTRE[0]) if u not in CENTRE)
    walks["settle+"] = (*walks["face0+"], catch)
    walks["settle-"] = (*walks["face0-"], *walks["face0+"][1:], catch)
    walks["direct"] = (CENTRE[0], catch)
    walks["other"] = (1619, catch)
    shots = {}
    for mode, walk in walks.items():
        hands = op.hand.copy()
        programmed = set()
        for u, v in pairwise(walk):
            if u not in programmed:
                hands[index[u]] = PEERS(u).index(v)
                programmed.add(u)
        opening = op.active.astype(np.int32)
        clear = mode.startswith("settle") or mode in ("direct", "other")
        if clear:
            opening[index[catch]] = 0
        bank = C["BASE"]["Settlement"](replace(op, stock=opening, hand=hands))
        bank = C["reserve"](bank, [index[walk[0]]])
        if mode != "dark":
            C["admit"](bank, [index[walk[0]]], limit=0)
        start = price(bank, index)
        flight = []
        returns = []
        final_packet = None
        for u, v in pairwise(walk):
            du, cv = int(bank.debit[index[u]]), int(bank.credit[index[v]])
            if clear and v == catch:
                final_packet = [
                    bank.known[index[u]].tolist(),
                    bank.page[index[u]].tolist(),
                ]
            previous = int(bank.debit.sum())
            for _ in range(4):
                bank.advance(limit=1)
                if int(bank.debit.sum()) != previous:
                    break
            assert bank.debit[index[u]] == du + 1 and bank.credit[index[v]] == cv + 1, (
                mode,
                u,
                v,
            )
            flight.append(
                [
                    u,
                    v,
                    int(bank.words(index[u])[-1]),
                    int(bank.words(index[v])[-1]),
                    du + 1,
                    cv + 1,
                ]
            )
            if clear and v == CENTRE[0]:
                returns.append(price(bank, index))
        if clear:
            bank.advance()
            assert bank.settled
        assert int(bank.debit.sum()) == int(bank.credit.sum()) == len(flight)
        shots[mode] = {
            "before": start,
            "flight": flight,
            "after": price(bank, index),
            "returns": returns,
        }
        if clear:
            shots[mode]["catch"] = {
                "book": list(bank.journal(index[catch])),
                "packet": final_packet,
            }
    return {"roster": roster, "shots": shots}


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable checks. --record writes a missing archive.")
    raw = json.dumps(take(), sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if sys.argv[1:] and not path.exists():
        with path.open("xb") as fp:
            fp.write(gzip.compress(raw, mtime=0))
    assert raw == gzip.decompress(path.read_bytes())
    print("All free flights, refusals and paid probe tickets reproduced.")
