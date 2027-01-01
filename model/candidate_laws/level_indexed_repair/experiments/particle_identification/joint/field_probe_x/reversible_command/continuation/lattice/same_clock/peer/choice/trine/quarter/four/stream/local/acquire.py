"""Two equal-size offers and one moved station, then separate work purchases."""

from collections import Counter
from dataclasses import replace
from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys
import numpy as np

HERE = Path(__file__).resolve().parent
A = run_path(str(HERE.parent / "acquire.py"))
from continuation import reserve, advance_reserved  # noqa: E402
from engine import Settlement, totals  # noqa: E402

PULSES = {"A": (3, 3, 8), "B": (1, 2, 17), "C": (3, 3, 6)}
DEPOSIT = 80000
TRIGGER = 520
JOBS = (16, 64, 256, 1026)


def setup(level, priority, seed=1477):
    ids = A["SITES"][level]
    p = A["prepare"](level, seed=seed, reverse_priority=priority)
    assert p.active[ids].all()
    sink = (max(*ids, int(p.bea)) // 2 + 1) * 2
    near = np.full((sink + 1, 3), sink, dtype=np.int32)
    order = np.full_like(near, -1)
    for i in ids:
        near[i] = [u if u in ids else sink for u in p.near[i]]
        peers = [u for u in p.priority[i] if u in ids]
        order[i, : len(peers)] = peers
    active = np.zeros(sink + 1, dtype=bool)
    active[ids] = True
    stock = active.astype(np.int32)
    stock[7] += DEPOSIT
    return ids, replace(
        p,
        names=p.names[: sink // 2],
        sink=sink,
        near=near,
        priority=order,
        active=active,
        hand=p.hand[: sink + 1].copy(),
        stock=stock,
        sources=[7],
        mask=np.zeros_like(stock, dtype=np.uint8),
    )


def price(a, bank, ids, reverse):
    def opening(amount):
        stock = a.active.astype(np.int32)
        stock[0] += amount
        return replace(a, stock=stock, hand=bank.hand.copy(), sources=[0])

    def buy(amount):
        child = reserve(bank, {0: amount})
        advance_reserved(child, {0: amount}, reverse=reverse)
        assert child.settled
        return [
            child.words(u)[int(bank.credit[u] + bank.debit[u]) :].tobytes().hex()
            for u in ids
        ]

    out = {}
    for target in JOBS:
        lo, hi = 0, target
        while hi - lo > 1:
            m = (lo + hi) // 2
            if totals(opening(m))[2][0].sum() >= target:
                hi = m
            else:
                lo = m
        out[str(target)] = [hi, buy(lo), buy(hi)]
    return out


def pulse(a, ids, offer, reverse):
    due = Counter(ids[i] for i in offer)
    b = reserve(Settlement(a), due)
    dates = {}
    while due:
        # No receiver can take more than three payments in one intake.
        # Skip only visits on which all remaining triggers are unreachable.
        steps = max(1, 2 * ((TRIGGER - max(int(b.credit[i]) for i in due) - 1) // 3))
        before = {i: int(b.credit[i]) for i in due}
        b.advance(limit=steps, reverse=reverse)
        assert not b.settled
        take = {}
        for u in list(due):
            if b.credit[u] >= TRIGGER:
                assert steps == 1 and before[u] < TRIGGER
                dates[str(u)] = int(b.credit[u] + b.debit[u])
                take[u] = due.pop(u)
        if take:
            advance_reserved(b, take, limit=0)
    return b, dates


def release(a, ids, offer, reverse):
    b, dates = pulse(a, ids, offer, reverse)
    b.advance(reverse=reverse)
    assert b.settled and b.stock[a.sink] == DEPOSIT + len(offer)
    return b, dates


def trial(a, ids, offer, reverse):
    b, dates = release(a, ids, offer, reverse)
    return dict(
        at=dates,
        words=[b.words(i).tobytes().hex() for i in ids],
        jobs=price(a, b, ids, reverse),
    )


def acquire(level, priority, seed=1477):
    ids, a = setup(level, priority, seed)
    trials = {}
    for key, offer in PULSES.items():
        book = trial(a, ids, offer, False)
        assert book == trial(a, ids, offer, True)
        trials[key] = book
        print(
            level,
            priority,
            key,
            book["at"],
            [q[0] for q in book["jobs"].values()],
            flush=True,
        )
    return dict(
        level=level,
        reverse_priority=priority,
        ids=ids,
        addresses=[a.address(u) for u in ids],
        sink=a.sink,
        near=a.near[ids].tolist(),
        order=a.priority[ids].tolist(),
        first=a.hand[ids].tolist(),
        trials=trials,
    )


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    raw = json.dumps(
        [acquire(n, p) for n in (2, 202) for p in (False, True)],
        sort_keys=True,
        separators=(",", ":"),
    ).encode()
    path = HERE / "books.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as f:
            f.write(compress(raw, mtime=0))
    assert decompress(path.read_bytes()) == raw
    print(sha256(raw).hexdigest())
