"""Buy jobs at two recurring natural receipts after an equally funded guide exposure."""

import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE.parent / "capture.py"))
BASE, C = LAB["BASE"], LAB["C"]
A, B = 1582, 3432


def acquire():
    opening = BASE["prepare"](202, seed=1480)
    names = {u: BASE["name"](opening, u) for u in range(opening.sink)}
    ids = {v: u for u, v in names.items()}
    bank = BASE["Settlement"](opening)
    target = int(opening.stock.sum() - opening.active.sum())
    maximum = int(((opening.near == opening.sink) & opening.active[:, None]).sum())
    while target - int(bank.stock[-1]) > 1:
        bank.advance(limit=max(1, (target - int(bank.stock[-1]) - 2) // maximum))
    assert target - int(bank.stock[-1]) == 1
    walk = LAB["load"](LAB["ENSEMBLE"])["1480"]["lastWalk"]

    def compact(ticket):
        if ticket is None:
            return None
        u, v, *rest = ticket
        return [ids[u], ids.get(v), *rest]

    def free_issue(child, u):
        prior = int(child.debit[u])
        while int(child.debit[u]) == prior:
            child.advance(limit=1)
            assert not child.settled
        sent = int(child.words(u)[-1])
        v = int(child.near[u, sent & 7])
        if v == opening.sink:
            return [u, None, sent, None, int(child.debit[u]), None]
        return [u, v, sent, int(child.words(v)[-1]), int(child.debit[u]), int(child.credit[v])]

    for ticket in walk[:325]:
        assert free_issue(bank, ids[ticket[0]]) == compact(ticket)
    assert bank.credit[A] == 802 and bank.stock[A] == 2

    def price(child, at):
        bids = []
        for bid in (0, 1):
            tested = C["reserve"](child, [at])
            C["admit"](tested, [at] * bid, limit=0)
            bids.append(compact(BASE["pay"](tested, at)))
        return bids

    arms = {}
    used = {A, B}
    for case, source in (("original", None), ("sham", 295), ("active", 4849)):
        grants = [] if source is None else [source]
        child = C["reserve"](bank, grants)
        C["admit"](child, grants, limit=0)
        pilot = []
        u = source
        while u is not None:
            assert u not in (A, B)
            ticket = compact(BASE["pay"](child, u))
            assert ticket
            pilot.append(ticket)
            u = ticket[1]
        assert np.array_equal(child.stock[:-1], bank.stock[:-1])
        assert int(child.stock[-1] - bank.stock[-1]) == len(grants)
        for at in (A, B):
            assert child.words(at).tobytes() == bank.words(at).tobytes()
        events, tasks = [], {}
        u = A
        while u is not None:
            if u in (A, B):
                tasks[len(events)] = [price(child, at) for at in (A, B)]
            ticket = free_issue(child, u)
            events.append(ticket)
            u = ticket[1]
        child.advance()
        assert child.settled
        if source is None:
            assert events == [compact(t) for t in walk[325:]]
        for ticket in pilot + events:
            used.update(v for v in ticket[:2] if v is not None)
        for prices in tasks.values():
            for bids in prices:
                for ticket in bids:
                    if ticket:
                        used.update(v for v in ticket[:2] if v is not None)
        arms[case] = dict(pilot=pilot, science=events, tasks=tasks)
    chart = {u: [names[u], [int(v) if v != opening.sink else None for v in opening.near[u]],
                 [int(v) for v in opening.priority[u] if v >= 0]] for u in sorted(used)}
    return dict(start=compact(walk[324]), chart=chart, arms=arms)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    data = acquire()
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    archive = HERE / "books.json.gz"
    if sys.argv[1:] and not archive.exists():
        with archive.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(archive.read_bytes()) == raw
    print("Three full native continuations and both local work bids at all six encounter gates match.")
