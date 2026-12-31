"""Cross the two paths around 100 and read the first payment at 73 or 139."""

import argparse
from pathlib import Path
from runpy import run_path
import sys

ARC = run_path(str(Path(__file__).with_name("peer_arc.py")))
W, S, D, LAB = (ARC[k] for k in ("W", "S", "D", "LAB"))
TRIALS = {"AA": (2, False), "BB": (2, False), "AB": (2, True), "BA": (2, True),
          "AA11": (11, True), "early": (10, True), "late": (12, True)}
GUIDE = (133, 98, 129, 94, 127, 92, 65, 40, 23, 38, 21, 8, 3, 0, 7,
         18, 35, 52, 79, 108, 81, 112, 149, 190, 227, 180, 223, 176,
         137, 104, 75, 54, 33, 16, 29, 48, 73, 102, 139, 178)
LOW = (71, 46, 27, 12, 27, 44, 67, 42, 25, 12, 5, 14, 31, 50, 73)


def mounting(route, u, long, matched):
    start, stop = route
    high = [135, 174, 219, 264, *D["visit"](264, (215, 319, *ARC["TREE"][:u])),
            219, 268, 229, 182, 143, 106, 139]
    # Keep the inactive arms mounted. In particular 213 pays 168 in the
    # setup even on the short branch and 133 always pays 172.
    exits = dict(S["first_exits"]([133, 168, 131, 168], [170, 135], high,
                                 [213, 262], [96, 71], LOW, [77, 100, 71], GUIDE))
    exits[170] = 135 if start == "A" else 131
    exits[100] = 71 if start == "A" else 135
    exits[106] = 139 if stop == "A" else 77
    exits[50] = 73 if stop == "B" else 77
    exits[7] = 18 if long else 16
    if matched:
        exits.setdefault(172, 211)
    return tuple(exits.items())


def acquire(matched):
    cases = {}
    for bank, reverse in LAB["S"]["openings"]():
        b, fill = D["supply"](bank)
        for key, (u, long) in TRIALS.items():
            settings = mounting(key[:2] if key.startswith(("A", "B")) else "AA", u, long, matched)
            row = LAB["run"](b, reverse, settings, ((131, 1), (133, 1)))
            row["fill"] = fill
            assert cases.setdefault(key, row) == row
    seen = {u for row in cases.values() for k in ("paid", "books") for u in row[k]}
    chart = {u: [bank.near[int(u)].tolist(), bank.priority[int(u)].tolist()] for u in seen}
    return dict(cases=cases, chart=chart, sink=bank.a.sink)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true", help="Create a missing archive.")
    parser.add_argument("--match", action="store_true", help="Mount the turn at 172 on every branch.")
    args = parser.parse_args()
    if not __debug__:
        sys.exit("Enable assertions.")
    W["archive"](acquire(args.match), "ring_match" if args.match else "ring", args.record)
