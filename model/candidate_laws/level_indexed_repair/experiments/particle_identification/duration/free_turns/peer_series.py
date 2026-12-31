"""Time two returns in series on a single freely released surplus."""

import argparse
from collections import Counter
import gzip
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
D = run_path(str(HERE / "peer_double.py"))
S, Q = D["S"], D["Q"]
W = S["W"]


def mounting(n, m):
    path = [170, 135, 174, 219, 264, *D["visit"](264, D["SELECT"][:m]),
            219, 268, 229, 182, 225, 178, 139, 106, 77, 50, 31, 14, 29, 16, 33,
            52, *S["visit"](52, S["LEFT"][:n]), 35, 18, 7, 0, 5, 12, 27, 46, 71, 100, 135]
    doors = dict(S["first_exits"](path))
    doors.update({56: 83, 81: 54})
    return tuple(doors.items())


def flight(bank, reverse, n, m, fix, *, tail=(), close=False, extra=False):
    mounted, fill = D["supply"](bank)
    settings = mounting(n, m) + tail
    assert len(dict(settings)) == len(settings)
    if fix:
        settings = ((133, 168),) + settings
    # Station 12 is itself mounted here and can need both setup grants.
    b = Q["reserve"](mounted, {u: 2 for u, _ in settings} | {170: 3, 12: 3})
    paid, actions = W["S"]["turn"](b, settings)
    assert np.array_equal(b.stock[:b.a.sink], mounted.stock[:b.a.sink])
    cut = b.credit + b.debit
    grant = Q["admit"](b, 170, 1)
    visits, cuts = Counter(), {}
    while not b.settled:
        prior = b.credit.copy()
        b.advance(limit=1, reverse=reverse)
        arrivals = np.flatnonzero(b.credit != prior)
        if not len(arrivals):
            continue
        assert len(arrivals) == 1 and int((b.credit-prior).sum()) == 1
        u = int(arrivals[0])
        visits[u] += 1
        earlier = u in (135, 215, 52) and visits[u] <= 2
        late = close and u in (135, 215) and visits[u] == 4
        if earlier or late or (extra and u in (172, 166) and visits[u] in (1, 3)):
            cuts[f"{u}/{visits[u]}"] = W["assay"](b, cut, u, reverse)
    assert max(b.stock[:b.a.sink]) <= 1
    return dict(paid=paid, actions=actions, grants=[grant], fill=fill, cuts=cuts,
                prefix={}, books=Q["words"](b, cut))


def acquire(fix):
    cases = {}
    for bank, reverse in W["S"]["openings"]():
        for n in range(10, 14):
            for m in range(17, 21):
                row = flight(bank, reverse, n, m, fix)
                assert cases.setdefault(f"{n}/{m}", row) == row
    seen = {u for row in cases.values() for k in ("paid", "books") for u in row[k]}
    for row in cases.values():
        for cut in row["cuts"].values():
            for arm in cut["arms"].values():
                seen.update(arm["price"]["books"])
    chart = {u: [bank.near[int(u)].tolist(), bank.priority[int(u)].tolist()] for u in seen}
    return dict(cases=cases, chart=chart, sink=bank.a.sink)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true", help="Create a missing archive.")
    parser.add_argument("--fix", action="store_true", help="Restore the earlier payment to 172.")
    args = parser.parse_args()
    if not __debug__:
        sys.exit("Enable assertions.")
    raw = json.dumps(acquire(args.fix), sort_keys=True, separators=(",", ":")).encode()
    path = HERE / ("peer_refit.json.gz" if args.fix else "peer_series.json.gz")
    if args.record:
        with path.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print("Both service orders agree.", sha256(path.read_bytes()).hexdigest())
