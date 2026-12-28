"""Free junction flights and local work challenges on complete settled Level 0 openings."""

import argparse
import ctypes
import gzip
import itertools
import json
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[2]))
from continuation import reserve, advance_reserved  # noqa: E402
from engine import FIELDS, Settlement, View, native  # noqa: E402
from opening import prepare  # noqa: E402

N = 38


def cut(bank):
    return bank.credit + bank.debit


def changes(bank, before):
    return {
        str(u): bank.words(u)[before[u] :].tobytes().hex()
        for u in range(N)
        if cut(bank)[u] != before[u]
    }


def meter(bank, site):
    """Grant-free tasks until the first refusal, on a disposable copy."""
    copy = reserve(bank, [])
    action = np.array([site], dtype=np.int32)
    view = View(*(getattr(copy, k).ctypes.data for k in FIELDS))
    before = cut(copy)
    for _ in range(3):
        status = native().mounted(
            ctypes.byref(view),
            copy.a.sink,
            copy.a.bea,
            copy.front.shape[1],
            action.ctypes.data,
            1,
        )
        if status == 8:
            return dict(refusal=status, tickets=changes(copy, before))
        assert status == 0
    raise AssertionError("Exceeded the two funded inputs")


def flight(cold, donors, relay, hub):
    """Stop at the hub's scientific receipt count, resume through the boundary."""
    bank = reserve(cold, donors)
    advance_reserved(bank, donors, limit=0)
    launch_meters = {str(u): meter(bank, u) for u in donors}
    start = cut(cold)
    arrival = int(cold.credit[hub]) + len(donors)
    while bank.credit[hub] < arrival:
        assert not bank.settled
        bank.advance(limit=1)
    assert bank.credit[hub] == arrival and bank.debit[hub] == cold.debit[hub]
    before_work = cut(bank)
    to_hub = changes(bank, start)
    pay = meter(bank, hub)
    bank.advance(limit=1)
    departure = changes(bank, before_work)
    assert bank.debit[hub] == cold.debit[hub] + len(donors)
    payees = [
        int(bank.near[hub, raw & 7]) for raw in bytes.fromhex(departure[str(hub)])
    ]
    exit_meters = {str(u): meter(bank, u) for u in payees}
    previous = cut(bank)
    bank.advance()
    return dict(
        donors=list(donors),
        relay=relay,
        launchMeters=launch_meters,
        exitMeters=exit_meters,
        arrival=to_hub,
        meter=pay,
        departure=departure,
        rest=changes(bank, previous),
    )


def acquire(seed, reverse):
    cold = Settlement(
        prepare(0, placement=1, seed=seed, stock=4, reverse_priority=reverse)
    ).advance()
    assert cold.settled and cold.a.active[:N].all() and (cold.stock[:N] == 1).all()
    setups = []
    for hub in (0, 1):
        leaves = list(map(int, cold.near[hub]))
        singles = [leaf for leaf in leaves if cold.near[leaf, cold.hand[leaf]] == hub]
        pairs = list(itertools.combinations(singles, 2))
        controls = [
            (int(out), leaf)
            for leaf in singles
            for out in cold.near[leaf]
            if out != hub and cold.near[out, cold.hand[out]] == leaf
        ]
        runs = [flight(cold, [leaf], leaf, hub) for leaf in singles]
        runs.extend(flight(cold, pair, None, hub) for pair in pairs)
        runs.extend(flight(cold, [out], leaf, hub) for out, leaf in controls)
        setups.append(dict(hub=hub, blank=meter(cold, hub), runs=runs))
    return dict(
        seed=seed,
        reverse=reverse,
        cold=[cold.words(u).tobytes().hex() for u in range(N)],
        setups=setups,
    )


def record():
    cal = json.loads((HERE.parent / "results.json").read_bytes())["runs"][0][
        "apparatus"
    ]["near"]
    assert cal == prepare(0, stock=4).near[:N].tolist()
    return [
        acquire(seed, rev)
        for first in (3000, 4000)
        for seed in range(first, first + 64)
        for rev in (False, True)
    ]


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--record", action="store_true")
    args = ap.parse_args()
    dest = HERE / "books.json.gz"
    raw = json.dumps(record(), sort_keys=True, separators=(",", ":")).encode()
    if args.record:
        dest.write_bytes(gzip.compress(raw, mtime=0))
    assert raw == gzip.decompress(dest.read_bytes())
    print(
        "Reproduced paid scientific entries and work challenges for 256 settled preparations."
    )
