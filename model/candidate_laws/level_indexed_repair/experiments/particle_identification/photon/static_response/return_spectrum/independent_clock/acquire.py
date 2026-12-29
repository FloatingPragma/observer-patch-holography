"""Compare science departures on the independently prepaid neighbouring turn clock."""

from dataclasses import replace
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys
import numpy as np

HERE = Path(__file__).resolve().parent
STATIC = HERE.parents[1]
D = run_path(str(STATIC / "small.py"))
API, SMALL = D["API"], D["SMALL"]


def capture(level):
    filename = "books.json.gz" if level == 202 else "small.json.gz"
    reg = json.loads(gzip.decompress((STATIC / filename).read_bytes()))
    if level == 202:
        mesh, ids, _ = API["LAB"]["apparatus"](4)
    else:
        mesh = SMALL["prepare"](1, placement=1, stock=1)
        mesh = replace(mesh, mask=np.zeros_like(mesh.mask))
        ids = {u: u for u in reg["sites"]}
    sites = reg["sites"]
    loc = [ids[u] for u in sites]
    stations = {u: i for i, u in enumerate(loc)}
    src, motor = loc[0], loc[6]
    taps = list(map(int, mesh.near[motor]))
    assert set(taps) == {src, loc[12], loc[13]}
    groups = reg["groups"]["far/0"]
    hand = np.zeros_like(mesh.hand)
    hand[loc[:12]] = reg["initial"]

    def shot(stock, prio, science, power, retire=True):
        # One unused journal reservation covers the explicitly parked clock deposits.
        cold = (
            API["S"]
            .Settlement(replace(mesh, hand=hand, stock=stock, priority=prio))
            .advance()
        )
        bank = API["S"].reserve(
            cold, ([src] if science else []) + [motor] * (power + 1)
        )
        if power:
            API["S"].advance_reserved(bank, [motor] * power, limit=0)
        elif science:
            API["S"].advance_reserved(bank, [src], limit=0)
        triggered = not power
        launched = 0
        turns = []
        retired = []
        while not bank.settled:
            prev = bank.sent[motor].copy()
            bank.advance(limit=1)
            added = (bank.sent[motor] - prev).tolist()
            if sum(added) and len(turns) < power // 3:
                assert added == [1, 1, 1]
                turns.append([int(bank.credit[src]), int(bank.debit[src])])
                if retire:
                    for v in taps:
                        retired.append(
                            [
                                stations[v],
                                int(bank.credit[v]),
                                int(bank.debit[v]),
                                int(bank.stock[v]),
                                int(bank.stock[mesh.sink]),
                            ]
                        )
                        bank.stock[v] -= 1
                        bank.stock[mesh.sink] += 1
                if not triggered:
                    triggered = True
                    if science:
                        launched = int(bank.credit[src])
                        API["S"].advance_reserved(bank, [src], limit=0)
            if not retire and bank.debit[src]:
                break
        assert len(turns) == (power // 3 if retire else 1)
        assert bank.stock[mesh.sink] == len(retired)
        pages = {
            i: bank.words(u).tobytes().hex()
            for i, u in enumerate(loc)
            if bank.debit[u] + bank.credit[u]
        }
        assert sum(len(bytes.fromhex(p)) for p in pages.values()) == int(
            bank.debit.sum() + bank.credit.sum()
        )
        return dict(pages=pages, turns=turns, launch=launched, retired=retired)

    rows = {}
    for j, original in enumerate(groups[:162]):
        if j in (85, 161):
            stock = np.zeros_like(mesh.stock)
            stock[loc[:12]] = 1
            for orientation in ("native", "first", "last"):
                prio = mesh.priority.copy()
                if orientation != "native":
                    peers = [int(u) for u in prio[src] if u != motor]
                    prio[src] = (
                        [motor, *peers] if orientation == "first" else [*peers, motor]
                    )
                for science, power in [(True, 0), (True, 33), (False, 33), (True, 9)]:
                    arm = shot(stock, prio, science, power)
                    arm["sourcePriority"] = [stations[int(u)] for u in prio[src]]
                    rows[f"{j}/{orientation}/{int(science)}/{power}"] = arm
                if orientation == "native":
                    for science in (True, False):
                        rows[f"{j}/unretired/{int(science)}/33"] = shot(
                            stock, prio, science, 33, False
                        )
        for i, val in original.items():
            u = loc[int(i)]
            hand[u] = (int(hand[u]) + sum(x < 3 for x in bytes.fromhex(val))) % 3
    return rows


if __name__ == "__main__":
    assert __debug__ and sys.argv[1:] in ([], ["--record"])
    for level in (1, 202):
        result = capture(level)
        API["write_or_check"](
            f"return_spectrum/independent_clock/level{level}.json.gz",
            result,
            bool(sys.argv[1:]),
        )
    print("Replayed the independent clock on both complete-ring mountings.")
