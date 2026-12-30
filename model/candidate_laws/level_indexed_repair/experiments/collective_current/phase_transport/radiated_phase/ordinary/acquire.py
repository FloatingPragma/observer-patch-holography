"""Native ordinary windows at fixed physical addresses; retain complete local words."""

from dataclasses import replace
from functools import cache
from pathlib import Path
from runpy import run_path
import gzip
import json
import sys
import numpy as np

HERE = Path(__file__).resolve().parent
ACQ = run_path(str(HERE.parent / "acquire.py"))
RIG = ACQ["RIG"]
WINDOW = run_path(str(RIG["LAB"]["legacy"] / "mirror_run.py"))["window"]
from engine import Settlement


@cache
def opening(seed):
    a = WINDOW(44)
    # The public opening draws the full vector in physical-register order.
    # Drawing its necessary initial prefix avoids allocating the sphere.
    physical = np.random.default_rng(seed).integers(3, size=2*(max(a.names)+1), dtype=np.int32)
    hand = a.hand.copy()
    for i, h in enumerate(a.names):
        hand[2*i:2*i+2] = physical[2*h:2*h+2]
    return replace(a, seed=seed, hand=hand, stock=4*a.active.astype(np.int32))


def native(seed):
    a = opening(seed)
    ids, _, contacts = RIG["layout"](202)
    index = {h: i for i, h in enumerate(a.names)}
    slot = lambda u: 2 * index[u // 2] + u % 2
    source = slot(ids[RIG["CENTRE"]])
    prescribed = [(ids[x], ids[y]) for path in RIG["PATHS"] for x,y in zip(path,path[1:])]
    ready = all(a.near[slot(x), a.hand[slot(x)]] == slot(y) for x,y in prescribed)
    banks = {}
    for arm in ("blank", "local", *(("original",) if ready else ())):
        bank = Settlement(a)
        paid = []
        if arm == "local":
            first = ACQ["BASE"]["PAY"](bank, source)
            assert first and first[1] is not None
            second = ACQ["BASE"]["PAY"](bank, slot(int(first[1])))
            assert second
            paid.extend((first, second))
        if arm == "original":
            for x,y in prescribed:
                ticket = ACQ["BASE"]["PAY"](bank, slot(x))
                assert ticket and tuple(map(int,ticket[:2])) == (x,y)
                paid.append(ticket)
        bank.advance()
        assert bank.settled
        watched = set(ids.values())
        for ticket in paid:
            watched.update(map(int,ticket[:2]))
        banks[arm] = dict(payments=paid,
                         books={str(u):bank.words(slot(u)).tobytes().hex() for u in sorted(watched)})
    return {"available":ready, "banks":banks}


def main():
    results = {}
    for seed in range(1477,1493):
        results[seed] = native(seed)
        print(seed, flush=True)
    raw = json.dumps(results, sort_keys=True, separators=(",",":")).encode()
    path = HERE / "ordinary.json.gz"
    if sys.argv[1:] and not path.exists():
        path.write_bytes(gzip.compress(raw,mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw


if __name__ == "__main__":
    assert __debug__ and sys.argv[1:] in ([],["--record"])
    main()
