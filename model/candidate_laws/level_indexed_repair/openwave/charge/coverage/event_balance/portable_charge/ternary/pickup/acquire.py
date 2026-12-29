"""Prepare two compensated local turns and pay a three-slot scan to their common receiver."""

from itertools import product
from pathlib import Path
from runpy import run_path
import gzip
import json
import sys

HERE = Path(__file__).resolve().parent
TERNARY = run_path(str(HERE.parent / "acquire.py"))
PARENT = TERNARY["PARENT"]
LAB, reserve, settle, mounted = (
    TERNARY[k] for k in ("LAB", "reserve", "settle", "mounted")
)
date, changes = TERNARY["date"], TERNARY["new_words"]
A, B, CLOCK, RECEIVER = 0, 8, 16, 5


def pay(bank, u, n=1):
    for _ in range(n):
        assert mounted(bank, u) == 0


def add(bank, u, n):
    start = int(date(bank)[u])
    settle(bank, {u: n}, limit=0)
    assert bank.funding_log[u, start][-1] == n


def readings(bank, ids):
    rows = {}
    for u in (A, B, RECEIVER):
        trial = reserve(bank, [u])
        start = date(trial)
        add(trial, u, 1)
        pay(trial, u)
        priced = changes(trial, ids, start)
        trial = reserve(bank, [])
        start = date(trial)
        while True:
            result = mounted(trial, u)
            if result:
                assert result == 8
                break
        rows[str(u)] = {"price": priced, "free": changes(trial, ids, start)}
    return rows


def configure(bank, u, k):
    hand = int(bank.hand[u])
    others = [int(bank.near[u, (hand + i) % 3]) for i in range(3)]
    fund = []
    for i, v in enumerate(others):
        payer = u if i < k else v
        add(bank, payer, 1)
        fund.append(payer)
        if i < k:
            pay(bank, u)
    return fund


def experiment(cold, ids, turns, mode):
    before = date(cold)
    money = {}
    for u, k in zip((A, B), turns, strict=True):
        hand = int(cold.hand[u])
        for i in range(3):
            h = u if i < k else int(cold.near[u, (hand + i) % 3])
            money[h] = money.get(h, 0) + 1
    bank = reserve(cold, money)
    configured = []
    for u, k in zip((A, B), turns, strict=True):
        mark = date(bank)
        funds = configure(bank, u, k)
        configured.append([funds, changes(bank, ids, mark)])
    snap = readings(bank, ids)
    bank = reserve(bank, {A: 3, B: 3, CLOCK: 12})
    mark = date(bank)
    for u in (A, B, CLOCK):
        add(bank, u, 12 if u == CLOCK else 3)
    pay(bank, CLOCK, 3)
    for slot in range(3):
        order = (B, A) if mode == "reverse" else (A, B)
        for u in order:
            if (mode == "shutA" and u == A) or (mode == "shutB" and u == B):
                continue
            if u == A and mode in ("burst0", "burst2"):
                if slot == int(mode[-1]):
                    pay(bank, A, 3)
            else:
                pay(bank, u)
        pay(bank, CLOCK, 3)
    science = changes(bank, ids, mark)
    tail = list(bank.journal(RECEIVER))[int(before[RECEIVER]) + 1 :]
    return {
        "setup": configured,
        "prepared": snap,
        "science": science,
        "readout": readings(bank, ids),
        "receiverJournal": tail,
        "receiverCredits": [
            int(cold.credit[RECEIVER]),
            int(mark[RECEIVER] - bank.debit[RECEIVER]),
            int(bank.credit[RECEIVER]),
        ],
    }


def acquire():
    result = {}
    for collector, (placement, _) in PARENT["PLACEMENTS"].items():
        cold = (
            LAB["native_open"](5007, False)
            if placement == 1
            else LAB["Settlement"](
                LAB["prepare"](0, placement=placement, seed=5007, stock=4)
            ).advance()
        )
        assert cold.a.fallback_collector == collector
        ids = [u for u in range(40) if cold.a.active[u]]
        cases = [
            (a, b, s) for a, b, s in product(range(4), range(4), ("forward", "reverse"))
        ]
        cases.extend((1, 1, s) for s in ("burst0", "burst2", "shutA", "shutB"))
        result[str(collector)] = {
            f"{a}/{b}/{s}": experiment(cold, ids, (a, b), s) for a, b, s in cases
        }
    return result


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    raw = json.dumps(acquire(), sort_keys=True, separators=(",", ":")).encode()
    dest = HERE / "receipts.json.gz"
    if sys.argv[1:] and not dest.exists():
        with dest.open("xb") as out:
            out.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(dest.read_bytes()) == raw
    print("All 108 funded preparations, interrogations and cut probes reproduced.")
