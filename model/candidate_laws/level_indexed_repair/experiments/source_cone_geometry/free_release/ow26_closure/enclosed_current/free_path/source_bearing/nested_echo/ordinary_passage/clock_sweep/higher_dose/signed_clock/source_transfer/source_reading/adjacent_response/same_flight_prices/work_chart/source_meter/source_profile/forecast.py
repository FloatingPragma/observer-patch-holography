"""Predict the open-boundary readings and time-ordered path after a source purchase."""
from collections import Counter
from itertools import product
from pathlib import Path
from runpy import run_path
import json
import sys

HERE = Path(__file__).resolve().parent
PRIOR = run_path(str(HERE.parent / "transfer/forecast.py"))
HOMES = (5, 12, 25)
OUTSIDE = (0, 14, 27, 10, 42)
CONTROL = (2, 3, 4, 2)


def first_exit(u, phases, roster):
    hand = phases.copy()
    while u in HOMES:
        v = roster[u][0][hand[u]]
        hand[u] = (hand[u] + 1) % 3
        u = v
    return u


def recurrent(hand, roster):
    for u in HOMES:
        seen = set()
        while u in HOMES:
            if u in seen:
                return False
            seen.add(u)
            u = roster[u][0][(hand[u] - 1) % 3]
    return True


def codebook(roster):
    table = {}
    for values in product(range(3), repeat=3):
        hand = dict(zip(HOMES, values, strict=True))
        if recurrent(hand, roster):
            code = tuple(first_exit(u, hand, roster) for u in HOMES)
            assert code not in table
            table[code] = hand
    assert len(table) == 21
    return table


def settle(load, stock, hand, roster, sink):
    s, h = stock.copy(), hand.copy()
    issues = Counter()
    for u, n in zip((*HOMES, 35), load, strict=True):
        if n:
            _, debits, s, h = PRIOR["OLD"]["after_purchase"](u, n, s, h, roster, sink)
            issues.update(debits)
    return issues, s, h


def contacts(roster):
    return [(u,v) for u in HOMES for v in roster[u][0] if v in OUTSIDE]


def make():
    stock, start, roster, sink, _ = PRIOR["input_opening"]()
    table = codebook(roster)
    out = {}
    loads = [(*x,0) for x in product(range(6),repeat=3)] + [CONTROL]
    for load in loads:
        issues, s, h = settle(load, stock, start, roster, sink)
        assert all(stock[u] == s[u] == 1 for u in HOMES)
        code = tuple(first_exit(u, h, roster) for u in HOMES)
        assert all(table[code][u] == h[u] for u in HOMES)
        arcs = Counter()
        for u, n in issues.items():
            turns, tail = divmod(n, 3)
            for k in range(3):
                v = roster[u][0][(start[u]+k)%3]
                arcs[u,v] += turns + (k < tail)
        cut = [[arcs[u,v],arcs[v,u]] for u,v in contacts(roster)]
        route = PRIOR["BASE"]["BASE"]["local_route"](12, roster, sink, s, h)
        out[",".join(map(str,load))] = {"cut":cut, "exits":code, "flight":route}
    return out


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--freeze"]):
        raise SystemExit("Enable assertions. --freeze creates the predictions.")
    raw = json.dumps(make(), sort_keys=True, separators=(",",":"))+"\n"
    target = HERE/"forecast.json"
    if sys.argv[1:]:
        with target.open("x") as file:
            file.write(raw)
    assert target.read_text()==raw
    print("217 source profiles, boundary counts, three first exits and full free flights.")
