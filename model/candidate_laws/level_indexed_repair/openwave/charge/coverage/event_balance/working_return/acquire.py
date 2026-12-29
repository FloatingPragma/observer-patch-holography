"""Restore the old collector home on a different complete Level 0 opening."""

import argparse
from dataclasses import replace
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
PREVIOUS = run_path(str(HERE.parent / "acquire.py"))
LAB = PREVIOUS["LAB"]
Settlement, prepare = LAB["Settlement"], LAB["prepare"]
reserve, advance = LAB["reserve"], LAB["advance_reserved"]


def clocks(bank):
    return [[int(c), int(d)] for c, d in zip(bank.credit[:40], bank.debit[:40])]


def changed(bank, begin):
    return {str(u): bank.words(u)[sum(old):].tobytes().hex()
            for u, old in enumerate(begin) if sum(old) < bank.credit[u] + bank.debit[u]}


def exposure(opening, source):
    lab = reserve(opening, [source])
    start = clocks(lab)
    advance(lab, [source], limit=0)
    first, packets = None, []
    while not lab.settled:
        previous_credit = int(lab.credit[38])
        moving = [u for u in range(40) if lab.stock[u] > 1]
        assert len(moving) <= 1
        if moving:
            u, = moving
            debit, door = int(lab.debit[u]), int(lab.hand[u])
        lab.advance(limit=1)
        if moving and int(lab.debit[u]) == debit + 1:
            v = int(lab.near[u, door])
            if {u, v} & {31, 35, 38, 39}:
                # The sole payer cannot receive in this half. Its pages and
                # delivered dates after issue are exactly those it transmitted.
                packets.append([u, v, int(lab.credit[u]), int(lab.credit[v]),
                                int(lab.mask[u]), lab.known[u].tolist(), lab.page[u].tolist()])
        if first is None and int(lab.credit[38]) > previous_credit:
            first = {"books": changed(lab, start), "clocks": clocks(lab)}
    assert not lab.remaining
    return {"start": start, "books": changed(lab, start), "end": clocks(lab),
            "first38": first, "packets": packets}


def acquire():
    cold = LAB["native_open"](5007, False)
    shared, preparation = PREVIOUS["prepare"](cold, [1] * 14)
    archive = json.loads(gzip.decompress((HERE.parent / "receipts.json.gz").read_bytes()))
    assert preparation == archive["shared/0"]["preparation"] == archive["shared/1"]["preparation"]
    chart = prepare(0, placement=79, seed=5007, stock=1)
    assert chart.fallback_collector == 16 and shared.a.fallback_collector == 19
    active = [i for i in range(40) if chart.active[i]]
    survivors = sorted(set(active) & set(range(38)))
    inherited = shared.hand[survivors].tolist()
    assert (shared.stock[survivors] == 1).all() and (shared.mask[survivors] == 31).all()
    transferred = {}
    for hand38 in range(3):
        for hand39 in range(3):
            hand = chart.hand.copy()
            hand[survivors] = inherited
            hand[38:40] = [hand38, hand39]
            mask = chart.mask.copy()
            mask[:] = 0
            mask[survivors] = 31
            bank = Settlement(replace(chart, hand=hand, mask=mask)).advance()
            assert not bank.credit.any() and not bank.debit.any()
            transferred[f"{hand38}/{hand39}"] = [exposure(bank, u) for u in (0, 1)]

    # Independent native opening, original four holdings and five source masks.
    native = Settlement(prepare(0, placement=79, seed=5007, stock=4)).advance()
    live = reserve(native, [1] * 14)
    begin = clocks(live)
    for _ in range(14):
        advance(live, [1])
        assert live.settled
    assert not live.remaining
    return {
        "active": active, "near": chart.near[:40].tolist(), "priority": chart.priority[:40].tolist(),
        "survivors": survivors, "transferredDoors": inherited, "transferred": transferred,
        "coldControl": {"coldHands": native.hand[:40].tolist(), "preparation": changed(live, begin),
                        "readyDoors": live.hand[:40].tolist(), "arms": [exposure(live, u) for u in (0, 1)]},
    }


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions to verify the acquisitions.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    path = HERE / "receipts.json.gz"
    raw = json.dumps(acquire(), sort_keys=True, separators=(",", ":")).encode()
    if args.record and not path.exists():
        with path.open("xb") as stream:
            stream.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print("Reproduced 18 transferred releases and two independently settled controls.")
