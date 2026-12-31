"""Warm both local instruments with real returns before the timed release."""

from collections import Counter
import argparse
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

C = run_path(str(Path(__file__).with_name("peer_close.py")))
S = C["S"]
W, Q, D = S["W"], S["Q"], S["D"]
HOMES = (135, 215)


def warm(bank, reverse):
    """Stop at 170 on its receipt from 215. Park the surplus there."""
    b = Q["reserve"](bank, {170: 1})
    start = b.credit + b.debit
    grant = Q["admit"](b, 170, 1)
    while not b.settled:
        prior = b.credit.copy()
        b.advance(limit=1, reverse=reverse)
        if b.credit[170] > prior[170]:
            words = Q["words"](b, start)
            last = bytes.fromhex(words["170"])[-1]
            assert last >= 3
            if b.priority[170, last-3] == 215:
                break
    else:
        raise AssertionError("Missing payment to 170 from 215")
    assert b.stock[170] == 2
    park = [170, int(b.credit[170] + b.debit[170]), 1]
    b.stock[170] -= 1
    b.stock[b.a.sink] += 1
    b.advance(reverse=reverse)
    assert b.settled and words == Q["words"](b, start)
    # Each station with one or two issues can name the initial exit from
    # its own tape. Complete its turn with paid and parked transactions.
    settings = []
    cost = {}
    for key, raw in sorted(words.items(), key=lambda pair: int(pair[0])):
        u = int(key)
        out = [op for op in bytes.fromhex(raw) if op < 3]
        if len(out) % 3:
            settings.append((u, int(b.near[u, out[0]])))
            cost[u] = 3 - len(out) % 3
    c = Q["reserve"](b, cost)
    paid, actions = W["S"]["turn"](c, settings)
    assert Counter(t[0] for t, _ in actions) == cost
    assert all(str(h) not in paid for h in HOMES)
    assert np.array_equal(c.stock[:c.a.sink], bank.stock[:bank.a.sink])
    assert np.array_equal(c.hand, bank.hand)
    return c, dict(grant=grant, books=words, park=park, paid=paid, actions=actions)


def acquire():
    cases = {}
    for bank, reverse in W["S"]["openings"]():
        for n in (10, 13):
            for m in (17, 20):
                for name in ("direct", "two", "split", "three"):
                    mount = ((133, 168),) + S["mounting"](n, m) + C["TAILS"][name]
                    assert len(dict(mount)) == len(mount)
                    b, fill = D["supply"](bank)
                    b = Q["reserve"](b, {u: 2 for u, _ in mount} | {170: 3, 12: 3})
                    paid, actions = W["S"]["turn"](b, mount)
                    history = []
                    for _ in range(4):
                        b, cycle = warm(b, reverse)
                        history.append(cycle)
                    b = Q["reserve"](b, {170: 1})
                    start = b.credit + b.debit
                    grant = Q["admit"](b, 170, 1)
                    b.advance(reverse=reverse)
                    assert b.settled and max(b.stock[:b.a.sink]) <= 1
                    row = dict(paid=paid, actions=actions, fill=fill, history=history,
                               grants=[grant], prefix={}, books=Q["words"](b, start))
                    assert cases.setdefault(f"{n}/{m}/{name}", row) == row
    seen = {h for r in cases.values() for chunk in [r, *r["history"]]
            for k in ("paid", "books") for h in chunk[k]}
    chart = {u: [bank.near[int(u)].tolist(), bank.priority[int(u)].tolist()] for u in seen}
    return dict(cases=cases, chart=chart, sink=bank.a.sink)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true", help="Create a missing archive.")
    args = parser.parse_args()
    if not __debug__:
        sys.exit("Enable assertions.")
    C["W"]["archive"](acquire(), "period", args.record)
