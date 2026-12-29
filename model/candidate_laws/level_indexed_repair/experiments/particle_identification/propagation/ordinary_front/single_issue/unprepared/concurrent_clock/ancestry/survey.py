"""Backward union of all possible opening marks through the actual paid service."""

from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
SEARCH = run_path(str(HERE.parent / "search.py"))
BASE = SEARCH["BASE"]


def survey(return_trace=False):
    op = BASE["prepare"](202, seed=1480)
    bank = BASE["Settlement"](op)
    # Each source query asks for the pre-issue mark; each intake query for
    # the receiver mark immediately BEFORE that transfer. The sole live unit
    # makes the local science half unambiguous in the aligned native replay.
    history = []
    queries = {}
    route = []
    stock = 4
    active = np.flatnonzero(op.active)
    assert set(op.stock[active]) == {stock}
    un = SEARCH["NATIVE"]
    entry = un["load"](un["ENSEMBLE"])["1480"]
    ids = {BASE["name"](op, i): i for i in range(op.sink)}
    path = [ids[t[0]] for t in entry["lastWalk"]]
    start = next(
        j for j in range(len(path) - 18) if path[j] == 1582 and path[j + 18] == 3432
    )
    assert (
        entry["lastWalk"][start - 1][5] == 803
        and entry["lastWalk"][start + 17][5] == 1380
    )
    j = 0
    while j < start + 18:
        half = int(bank.progress[0])
        lane = half % 2
        old = bank.sent[lane : op.sink : 2].copy()
        bank.advance(limit=1)
        diff = bank.sent[lane : op.sink : 2] - old
        assert np.max(diff) <= 1 and np.min(diff) >= 0
        issued = (diff[:, 0] + 2 * diff[:, 1] + 4 * diff[:, 2]).astype(np.uint8)
        history.append(issued)
        if half < entry["firstCut"] or not np.any(issued):
            continue
        u, v = path[j : j + 2]
        t = entry["lastWalk"][j]
        assert (
            int(diff.sum()) == 1 and u % 2 == lane and issued[u // 2] == 1 << (t[2] % 8)
        )
        assert int(bank.words(u)[-1]) == t[2] and int(bank.words(v)[-1]) == t[3]
        assert int(bank.debit[u]) == t[4] and int(bank.credit[v]) == t[5]
        if j >= start:
            idx = j - start
            queries[half] = [(u, 2 * idx), (v, 2 * idx + 1)]
            route.append([u, v, t[4], t[5]])
        j += 1

    # A mark at an addressed receiver after one half is the union of its
    # prior mark and every actual incoming payer's mark. Reversing this OR
    # propagates the query bit to every possible antecedent. Payers and
    # receivers are in opposite lanes, including when several pay together.
    antecedents = np.zeros(op.sink + 1, dtype=np.uint64)
    for half in reversed(range(len(history))):
        lane = half % 2
        target = op.near[lane : op.sink : 2]
        source = antecedents[lane : op.sink : 2]
        issued = history[half]
        for k in range(3):
            selected = (issued & (1 << k)) != 0
            source[selected] |= antecedents[target[selected, k]]
        for u, bit in queries.get(half, ()):
            antecedents[u] |= np.uint64(1 << bit)
    result = [
        set(map(int, np.flatnonzero(antecedents & np.uint64(1 << b))))
        for b in range(36)
    ]
    if return_trace:
        return op, route, result, history, bank, min(queries)
    return op, route, result


if __name__ == "__main__":
    assert __debug__ and not sys.argv[1:]
    op, route, sets = survey()
    active = set(map(int, np.flatnonzero(op.active)))
    for i, (u, v, _, _) in enumerate(route):
        sent, prior = sets[2 * i : 2 * i + 2]
        assert sent == prior == active
        print(
            u,
            v,
            len(sent),
            len(prior),
            len(sent - prior),
            len(prior - sent),
            sorted(sent - prior)[:7],
            sorted(prior - sent)[:7],
        )
    print("eligible", len(active), "union", len(set.union(*sets)))
