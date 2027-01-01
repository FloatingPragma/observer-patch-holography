"""One local disturbance, an undisturbed continuation, separate direct job bills."""

from dataclasses import replace
from gzip import compress, decompress
from hashlib import sha256
from pathlib import Path
from runpy import run_path
import json
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
BEAT = run_path(str(HERE.parent / "acquire.py"))
A = BEAT["ARMS"]
METER = run_path(str(HERE.parents[1] / "purchase/acquire.py"))["price"]
TESTS = {
    "blank": (6, 0),
    "C1": (6, 1),
    "C2": (7, 1),
    "C3": (10, 1),
    "D1": (8, 1),
    "D2": (9, 1),
    "threeNear": (6, 3),
    "threeFar": (10, 3),
}


def opening(lab):
    """Use the exact contacts, hands, stocks and blank masks of the earlier run."""
    a, ids = A["setup"](lab["level"], lab["side"], lab["reverse_priority"], bias=False)
    mesh = A["prepare"](lab["level"], stock=1, reverse_priority=lab["reverse_priority"])
    assert ids == lab["ids"][:10] and a.sink == lab["sink"]
    ids = lab["ids"]
    near, priority = a.near.copy(), a.priority.copy()
    for i, u in enumerate(ids):
        peers = [v for v in mesh.priority[u] if v in ids]
        near[u] = [v if v in ids else a.sink for v in mesh.near[u]]
        priority[u, : len(peers)] = peers
        assert (
            near[u].tolist() == lab["near"][i]
            and priority[u].tolist() == lab["priority"][i]
        )
    stock, active, hand = a.stock.copy(), a.active.copy(), a.hand.copy()
    stock[ids] = lab["stock"]
    active[ids] = True
    hand[ids] = lab["hand"]
    return replace(
        a, near=near, priority=priority, stock=stock, active=active, hand=hand
    )


def trial(a, ids, site, amount, reverse):
    p, h = ids[:2]
    b = A["Settlement"](a)

    def reach(n, previous):
        b.advance(limit=2 * (n - previous), reverse=reverse)
        assert b.debit[h] == 3 * n
        for u, v in [(p, h), (h, p)]:
            event = 3 + a.priority[u].tolist().index(v)
            assert b.words(u).tolist().count(event) == n

    reach(64, 0)
    if amount:
        dose = {ids[site]: amount}
        b = A["reserve"](b, dose)
        A["advance_reserved"](b, dose, limit=0)
    bills = []
    jobs = None
    previous = 64
    for cut in range(169, 190):
        reach(cut, previous)
        previous = cut
        # This existing meter holds P and H, clears all stations ids[6:]
        # (including the added C leaf) and buys 1026 H issues on a copy.
        answer = METER(b, ids, "")
        assert not answer["test"]
        if jobs is None:
            jobs = answer["jobs"]
        assert jobs == answer["jobs"]
        bills.append([answer["clear"], answer["fresh"]])
    b.advance(reverse=reverse)
    assert b.settled and b.stock[a.sink] == 2048 + amount
    assert np.all(b.stock[ids] == 1)
    return dict(
        words=[b.words(u).tobytes().hex() for u in ids],
        front=[b.front[i, : b.credit[u]].tolist() for i, u in enumerate(ids[:2])],
        bills=bills,
    ), jobs


def acquire(lab):
    a = opening(lab)
    rows = {}
    common = None
    for name, (site, amount) in TESTS.items():
        for reverse in (False, True):
            frame, jobs = trial(a, lab["ids"], site, amount, reverse)
            assert rows.setdefault(name, frame) == frame
            if common is None:
                common = jobs
            assert jobs == common
    for key in ("words", "front"):
        assert rows["blank"][key] == lab[key]
    return dict(ids=lab["ids"], rows=rows, jobs=common)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    labs = json.loads(decompress((HERE.parent / "free.json.gz").read_bytes()))
    results = []
    for lab in labs:
        results.append(acquire(lab))
        print(
            lab["level"],
            lab["side"],
            lab["extension"],
            lab["reverse_priority"],
            flush=True,
        )
    raw = json.dumps(results, sort_keys=True, separators=(",", ":")).encode()
    target = HERE / "bills.json.gz"
    if sys.argv[1:]:
        with target.open("xb") as f:
            f.write(compress(raw, mtime=0))
    assert decompress(target.read_bytes()) == raw
    print(sha256(raw).hexdigest())
