"""Probe a disposable copy at the first real direct candidate receipt."""

from dataclasses import replace
import gzip
import json
from pathlib import Path
import runpy
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
LAB = runpy.run_path(str(HERE.parent / "acquire.py"))
S, RING, RIM, HANDS = (LAB[k] for k in ("S", "RING", "RIM", "HANDS"))
NATIVE = LAB["TRI"]["PAIR"]["NATIVE"]


def acquire(width):
    mesh, ids, stock = LAB["LAB"]["apparatus"](width)
    pilots = {i: S.chart(RIM[i])[0] for i in (3, 4)}
    groups = []
    for reverse in (False, True):
        order = mesh.priority
        if reverse:
            order = np.sort(mesh.near, axis=1)
            order[order == mesh.sink] = -1
        roster, cases = {}, {}
        for u in (*RING, *RIM, *pilots.values()):
            incoming = [
                2 * mesh.names[i // 2] + int(i % 2) for i in order[ids[u]] if i >= 0
            ]
            roster[str(u)] = [list(S.chart(u)), incoming]

        def pay(bank, u):
            old = NATIVE["counts"](bank)
            code = NATIVE["mounted"](bank, [ids[u]])
            return [code, NATIVE["delta"](bank, old)]

        def threshold(base, u):
            reserve = S.reserve(base, [ids[u]] * 2)
            attempts = [pay(reserve, u)]
            while attempts[-1][0] == 8 and len(attempts) < 3:
                S.advance_reserved(reserve, [ids[u]], limit=0)
                attempts.append(pay(reserve, u))
            assert attempts[-1][0] == 0
            return attempts

        def handling(base, target, pilot, early):
            bank = S.reserve(base, [ids[target], ids[pilot], ids[pilot]])
            S.advance_reserved(bank, [ids[target], ids[pilot], ids[pilot]], limit=0)
            return [
                pay(bank, u) for u in ((pilot, target) if early else (target, pilot))
            ]

        for marked in (False, True):
            hand = np.zeros_like(mesh.hand)
            hand[[ids[u] for u in RING]] = HANDS
            for i, pilot in pilots.items():
                v = RIM[i]
                assert pilot not in RING + RIM and not S.drain(pilot // 2)
                hand[ids[pilot]] = S.chart(pilot).index(v)
                if marked:
                    hand[ids[v]] = S.chart(v).index(RING[i])
            opening = S.Settlement(
                replace(mesh, stock=stock, hand=hand, priority=order)
            ).advance()
            for programme in ("34", "43"):
                base = opening
                rows = []
                for char in programme:
                    i = int(char)
                    u, v = RING[i], RIM[i]
                    off = threshold(base, v)
                    funds = [ids[u], ids[u]]
                    bank = S.reserve(base, funds)
                    S.advance_reserved(bank, funds, limit=0)
                    cuts, response = [], None
                    while not bank.settled:
                        old = NATIVE["counts"](bank)
                        bank.advance(limit=1)
                        words = NATIVE["delta"](bank, old)
                        if words:
                            cuts.append(words)
                        if str(v) in words:
                            assert response is None and bank.credit[ids[v]] == 1
                            response = dict(prefix=len(cuts), reply=threshold(bank, v))
                            if marked:
                                response["early"] = handling(bank, v, pilots[i], True)
                                response["late"] = handling(bank, v, pilots[i], False)
                    assert response
                    rows.append(dict(science=cuts, off=off, **response))
                    base = bank
                cases[f"{int(marked)}/{programme}"] = rows
        groups.append(dict(roster=roster, cases=cases))
    return dict(ring=RING, rim=RIM, groups=groups)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    data = acquire(3)
    assert data == acquire(6)
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    target = HERE / "books.json.gz"
    if sys.argv[1:] and not target.exists():
        with target.open("xb") as stream:
            stream.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(target.read_bytes()) == raw
    print(
        "Four tested first receipts, marked and bare, match on collars three and six for both priorities."
    )
