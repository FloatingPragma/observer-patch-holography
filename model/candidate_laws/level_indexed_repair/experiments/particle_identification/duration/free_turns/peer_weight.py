"""One free purchase. Use separate copies for work, withdrawals and replacements."""

from hashlib import sha256
from pathlib import Path
from runpy import run_path
import argparse
import gzip
import json

import numpy as np

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE / "peer_span.py"))
S, Q = LAB["S"], LAB["Q"]


def mounts():
    yield "plain", ()
    first = ((7, 16), (16, 33), (33, 52), (18, 7))
    for n in range(7, 11):
        yield str(n), first + tuple(t for t in LAB["turns"](n, 7, True) if t[0] != 102)
    yield "control", first + ((35, 52), (110, 79), (52, 79), (79, 108), (108, 79))


def assay(carrier, start, u, reverse):
    cut = carrier.credit + carrier.debit
    arms = {}
    for mode in ("original", "parked", "replaced"):
        b = Q["reserve"](carrier, {u: 2})
        parked = replacement = None
        if mode != "original":
            assert b.stock[u] >= 1
            b.stock[u] -= 1
            b.stock[b.a.sink] += 1
            parked = [u, int(cut[u]), 1]
            if mode == "replaced":
                replacement = Q["admit"](b, u, 1)
        # basket makes its own copy. No assay purchases enter the suffix.
        price = Q["basket"](b, u)
        b.advance(reverse=reverse)
        assert b.settled and max(b.stock[:b.a.sink]) <= 1
        arms[mode] = dict(parked=parked, replacement=replacement, price=price,
                          suffix=Q["words"](b, cut))
    return dict(prefix=Q["words"](carrier, start), home=u, version=int(cut[u]), arms=arms)


def flight(bank, mount, reverse):
    b = Q["reserve"](bank, {u: 2 for u, _ in mount} | {27: 1, 12: 1})
    paid, actions = S["turn"](b, mount)
    assert np.array_equal(b.stock[:b.a.sink], bank.stock[:bank.a.sink])
    start = b.credit + b.debit
    purchase = Q["admit"](b, 27, 1)
    cuts = {}
    visits = {12: 0, 52: 0}
    last = None
    while not b.settled:
        previous = b.credit.copy()
        b.advance(limit=1, reverse=reverse)
        arrived = np.flatnonzero(b.credit != previous)
        if not len(arrived):
            continue
        assert len(arrived) == 1 and int((b.credit-previous).sum()) == 1
        last = int(arrived[0])
        if last in visits and visits[last] < 2:
            visits[last] += 1
            cuts[f"{last}/{visits[last]}"] = assay(b, start, last, reverse)
    assert last is not None and max(b.stock[:b.a.sink]) <= 1
    cuts["rest"] = assay(b, start, last, reverse)
    return dict(paid=paid, actions=actions, purchase=purchase, cuts=cuts,
                books=Q["words"](b, start))


def acquire():
    cases = {}
    for bank, reverse in S["openings"]():
        for label, mount in mounts():
            row = flight(bank, mount, reverse)
            assert cases.setdefault(label, row) == row
    seen = {u for row in cases.values() for k in ("paid", "books") for u in row[k]}
    for row in cases.values():
        for cut in row["cuts"].values():
            for arm in cut["arms"].values():
                seen.update(arm["price"]["books"])
    chart = {u: [bank.near[int(u)].tolist(), bank.priority[int(u)].tolist()] for u in seen}
    return dict(cases=cases, chart=chart, sink=bank.a.sink)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true", help="Create the archive once.")
    args = parser.parse_args()
    if not __debug__:
        raise SystemExit("Enable assertions.")
    raw = json.dumps(acquire(), sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "peer_weight.json.gz"
    if args.record:
        with path.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print("Both service orders agree.", sha256(path.read_bytes()).hexdigest())
