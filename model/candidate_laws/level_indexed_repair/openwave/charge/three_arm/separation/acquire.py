"""Extract one weighed deposit and query the same junction and receiver."""

import ctypes
from dataclasses import replace
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
THREE = run_path(str(HERE.parent / "acquire.py"))
P = THREE["P"]
NATIVE = run_path(
    str(THREE["PI"] / "energy/rest_pair/optical_x/common_radar/acquire.py")
)
PAY = THREE["PAY"]
FORK = NATIVE["fork"]
ROUTES = run_path(str(HERE / "route.py"))["paths"]


def pages(bank, cut, names):
    return {
        str(names[int(i)]): bank.words(i)[cut[i] :].tobytes().hex()
        for i in np.flatnonzero(bank.credit + bank.debit != cut)
    }


def price(bank, ids, u, count):
    """Separate copies challenge the next one or two jobs, including failed bids."""
    trials = []
    for bid in range(count + 2):
        b = FORK(bank)
        b.stock[ids[u]] += bid
        paid = []
        for _ in range(count):
            ticket = PAY(b, ids[u])
            if ticket is None:
                break
            paid.append(
                [
                    int(ticket[0]),
                    int(ticket[1]) if ticket[1] is not None else None,
                    *ticket[2:],
                ]
            )
        trials.append(paid)
        if len(paid) == count:
            break
    assert len(trials[-1]) == count
    return trials


def commission(parent, ids, routes, withdrawals):
    b = FORK(parent)
    guide = {}
    for route in routes:
        for u, v in zip(route, route[1:]):
            assert guide.setdefault(u, v) == v
    for u in sorted(guide):
        i = ids[u]
        # Charge a cold, empty guide station its resident. All three catches
        # already have residents. The terminal remains vacant.
        assert b.stock[i] in (0, 1)
        resident = 1 - int(b.stock[i])
        b.stock[i] += resident
        target = P.chart(u).index(guide[u])
        turns = (target - int(b.hand[i])) % 3
        b.stock[i] += turns
        tickets = []
        for _ in range(turns):
            t = PAY(b, i)
            assert t is not None and t[1] is not None
            v = int(t[1])
            b.stock[ids[v]] -= 1
            b.stock[b.a.sink] += 1
            tickets.append(t)
        withdrawals.append([u, resident, tickets])
    return b


def until_junction(b, ids, junction, count):
    view = NATIVE["View"](*(getattr(b, k).ctypes.data for k in NATIVE["FIELDS"]))
    for _ in range(25):
        if b.credit[ids[junction]] == count or b.settled:
            break
        status = NATIVE["native"]().advance(
            ctypes.byref(view), b.a.sink, b.a.bea, b.front.shape[1], 0, 1
        )
        assert not status
    else:
        raise AssertionError("Missing junction cut")


def exposure(ready, ids, names, routes, selected, present):
    b = FORK(ready)
    stop = routes[selected][0]
    junction, terminal = routes[selected][-2:]
    i = ids[stop]
    if not present:
        b.stock[i] -= 1
        b.stock[b.a.sink] += 1
    start = b.credit + b.debit
    total = int(b.stock.sum())
    b.stock[i] += 1
    b.progress[1] = 0
    until_junction(b, ids, junction, int(ready.credit[ids[junction]]) + 1)
    early = pages(b, start, names)
    bid_at_join = price(b, ids, junction, 2)
    split = b.credit + b.debit
    until_junction(b, ids, junction, -1)
    assert b.settled
    assert b.stock.sum() == total + 1
    roster = sorted(set().union(*routes))
    return dict(
        early=early,
        late=pages(b, split, names),
        join=bid_at_join,
        local={str(u): price(b, ids, u, 1) for u in roster},
    )


def acquire(width, reverse, tagged):
    cold, ids, workers, stops = THREE["opening"](width, reverse, False)
    chart = {u: P.chart(u) for u in ids}
    routes = ROUTES(chart, stops, set(workers), lambda u: P.drain(u // 2))
    if tagged:
        # The positive control marks each initially vacant receiver before
        # the science source fires. Its incoming paid words remain unmarked.
        mask = cold.a.mask.copy()
        for j, u in enumerate(stops):
            mask[ids[u]] = 1 << j
        cold = P.Settlement(replace(cold.a, mask=mask)).advance()
    names = {i: u for u, i in ids.items()}
    roster = {}
    parent, paid = THREE["OLD"]["measure"](cold, ids, THREE["DONORS"], roster)
    archive = json.loads(gzip.decompress((HERE.parent / "books.json.gz").read_bytes()))
    assert (
        json.loads(json.dumps(paid))
        == archive["archive"][str(int(reverse))]["shots"]["0/joint"]["stages"][0]
    )
    initial = {str(u): price(parent, ids, u, 1) for u in stops}
    direct, placement = THREE["OLD"]["measure"](cold, ids, stops, {})
    direct_prices = {str(u): price(direct, ids, u, 1) for u in stops}
    assert not placement["books"]
    for u in stops:
        assert len(initial[str(u)]) == 2
        if not tagged:
            assert (
                initial[str(u)][1][0]
                == archive["archive"][str(int(reverse))]["shots"]["0/joint"]["bids"][
                    str(u)
                ][1]
            )
    jobs = []
    ready = commission(parent, ids, routes, jobs)
    pre = {str(u): price(ready, ids, u, 1) for u in sorted(set().union(*routes))}
    shots = {
        f"{k}/{state}": exposure(ready, ids, names, routes, k, state == "catch")
        for k in range(3)
        for state in ("catch", "withdrawn")
    }
    labels = set().union(*routes)
    for u, _, ts in jobs:
        labels.update(int(t[1]) for t in ts)
    labels.update(
        int(t[1])
        for row in shots.values()
        for bids in row["local"].values()
        for trial in bids
        for t in trial
        if t[1] is not None
    )
    labels.update(
        int(t[1])
        for row in shots.values()
        for trial in row["join"]
        for t in trial
        if t[1] is not None
    )
    labels.update(
        int(t[1])
        for bids in (*pre.values(), *initial.values())
        for trial in bids
        for t in trial
        if t[1] is not None
    )
    ports = {
        str(u): [chart[u], [names[int(v)] for v in ready.priority[ids[u]] if v >= 0]]
        for u in labels
    }
    return dict(
        routes=routes,
        ports=ports,
        initial=initial,
        placement=placement,
        direct=direct_prices,
        prepared=pre,
        jobs=jobs,
        shots=shots,
    )


if __name__ == "__main__":
    assert __debug__ and sys.argv[1:] in ([], ["--record"])
    result = {}
    for reverse in (False, True):
        for tagged in (False, True):
            row = acquire(4, reverse, tagged)
            assert row == acquire(7, reverse, tagged)
            result[f"{int(reverse)}/{int(tagged)}"] = row
    raw = json.dumps(result, sort_keys=True, separators=(",", ":")).encode()
    file = HERE / "books.json.gz"
    if sys.argv[1:] and not file.exists():
        with file.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(file.read_bytes()) == raw
    print("Both receiving priorities, tag controls and collars reproduce.")
