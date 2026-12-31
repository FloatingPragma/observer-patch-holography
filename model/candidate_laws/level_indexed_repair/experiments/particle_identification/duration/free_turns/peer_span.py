"""Acquire the calibrated peer brackets on the reference service."""

from hashlib import sha256
from pathlib import Path
from runpy import run_path
import gzip
import json
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
S = run_path(str(HERE / "source_race.py"))
Q = S["Q"]
TRIGGERS = {"early": (0, 7), "late": (5, 12)}


def wait_for(b, start, pair, reverse):
    payer, home = pair
    receipt = 3 + b.priority[home].tolist().index(payer)
    while receipt not in b.words(home)[start[home]:]:
        assert not b.settled
        b.advance(limit=1, reverse=reverse)
    return Q["words"](b, start)


def run(bank, aim, when, reverse, extra=(), buyer=None, loop=None):
    # As in payer_launch, reserve unused space for the parked deliveries.
    reserve = {12: 4, 46: 2, 69: 2, 44: 2, 16: 3} | {u: 2 for u, _ in extra}
    mount = ((12, 27), (46, 27), (69, 44), (44, aim), *extra)
    if loop is not None:
        mount = extra
        reserve[27] += 1
        reserve[69] += loop
    elif buyer is not None:
        reserve[buyer] = reserve.get(buyer, 0) + 97
    b = Q["reserve"](bank, reserve)
    paid, actions = S["turn"](b, mount)
    assert np.array_equal(b.stock[:b.a.sink], bank.stock[:b.a.sink])
    cut = b.credit + b.debit
    prefix = {}
    if loop is not None:
        grants = [Q["admit"](b, 27, 1), Q["admit"](b, 69, loop)]
    elif buyer is None:
        grants = [Q["admit"](b, u, 1) for u in (12, 46)]
        if when in TRIGGERS:
            prefix = wait_for(b, cut, TRIGGERS[when], reverse)
        if when != "off":
            grants.append(Q["admit"](b, 16, 3))
    else:
        grants = [Q["admit"](b, buyer, 97)]
    b.advance(reverse=reverse)
    assert b.settled and max(b.stock[:b.a.sink]) <= 1
    return dict(paid=paid, actions=actions, grants=grants, prefix=prefix, books=Q["words"](b, cut))


def settings(stage):
    if stage == "loop":
        for i in (0, 1):
            for m in (2, 3):
                mount = ((27, 44), (69, 44), (44, 67), (94, 67), (98, 133),
                         (67, 94 if i else 44), (96, 69 if m == 2 else 131))
                yield f"{i}/{m}", None, m, mount
    elif stage == "first":
        for i in (0, 1):
            extra = ((67, 94 if i else 44), (94, 67), (52, 35 if i else 33), (35, 52))
            for u in (27, 44, 16, 33):
                yield f"{i}/{u}", 67, u, extra
    elif stage == "race":
        for n, (a, b) in enumerate(((33, 52), (35, 52), (79, 52), (79, 110)), 5):
            extra = ((67, 44), (102, 73), (35, 52), (110, 79), (52, a), (79, b))
            for when in TRIGGERS:
                yield f"{n}/{when}", 67, when, extra
    elif stage == "change":
        for i in (0, 1):
            for j in (0, 1):
                extra = ((67, 94 if i else 44), (94, 67), (52, 35 if j else 33), (35, 52))
                for when in TRIGGERS:
                    yield f"{i}/{j}/{when}", 67, when, extra
    else:
        for aim in (27, 69, 67):
            for when in ("off", "opening", "early", "late"):
                yield f"{aim}/{when}", aim, when, ()


def acquire(stage):
    cases = {}
    for bank, reverse in S["openings"]():
        for name, aim, when, extra in settings(stage):
            case = run(bank, aim, when, reverse, extra, buyer=when if stage == "first" else None,
                       loop=when if stage == "loop" else None)
            assert cases.setdefault(name, case) == case
    seen = {u for row in cases.values() for k in ("paid", "books") for u in row[k]}
    chart = {u: [bank.near[int(u)].tolist(), bank.priority[int(u)].tolist()] for u in seen}
    return dict(cases=cases, chart=chart, sink=bank.a.sink)


if __name__ == "__main__":
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stage", choices=("span", "unit", "change", "extra", "race", "first", "loop"))
    parser.add_argument("--record", action="store_true", help="Create a missing comparison archive.")
    args = parser.parse_args()
    if not __debug__:
        raise SystemExit("Enable assertions.")
    if args.stage in ("unit", "extra"):
        collect = run_path(str(HERE / "payer_pulses.py"))["collect"]
        data = collect((7, 16, 18, 0, 29, 33, 52, 54) if args.stage == "unit" else (44, 67, 94, 35, 25, 42))
    else:
        data = acquire(args.stage)
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / f"peer_{args.stage}.json.gz"
    if args.record:
        with path.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print("Both service orders agree.", sha256(path.read_bytes()).hexdigest())
