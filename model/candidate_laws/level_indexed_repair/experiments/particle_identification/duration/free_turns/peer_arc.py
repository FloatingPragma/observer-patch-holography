"""Compare increments at 52 and 215 with two routes to a common listener."""

from pathlib import Path
from runpy import run_path
import argparse
import sys

W = run_path(str(Path(__file__).with_name("peer_window.py")))
S, D, LAB = W["S"], W["D"], W["LAB"]
ARC = (35, 18, 9, 20, 37, 58, 85, 114, 151, 188, 147, 184, 145, 186, 149,
       112, 141, 104, 137, 102, 139, 106, 143, 182, 229, 268)
BYPASS = ARC[:3] + (2, 1, 6, 17, 28, 15, 4, 13, 24, 11, 22, 39) + ARC[3:]
# Keep 215's setup fixed. At each new home visit the last child first
# on the shortest route, so the next exit is always the parent.
TREE = (260, 315, 213, 262, 317, 217, 266, 172, 211, 258, 166, 209, 256, 164, 205,
        252, 160, 203)


def mounting(k, n, u, reroute):
    arc = BYPASS if reroute else ARC
    j = (17 if reroute else 11) + k
    left = [100, 77, 50, 73, 48, 29, 16, 33, 52, *S["visit"](52, S["LEFT"][:n]), *arc[:j+1]]
    selected = (215, 319, *TREE[:u])
    right = [174, 219, 264, *D["visit"](264, selected), 219, *arc[j:][::-1]]
    assert len(left) == 10+2*n+j and len(right) == len(arc)+8+2*u-j
    turns = dict(S["first_exits"](left, right))
    turns[100] = 135
    if reroute:
        turns[174] = 135
    return ((170, 135), (135, 174), (56, 83), (133, 168)) + tuple(turns.items())


def acquire(reroute):
    grants = ((100, 1), (174 if reroute else 170, 1))
    cases = {}
    for bank, reverse in LAB["S"]["openings"]():
        b, fill = D["supply"](bank)
        for k in range(2, 18 if reroute else 15):
            for n in (1, 2):
                for u in (k, k+1):
                    turns = mounting(k, n, u, reroute)
                    row = LAB["run"](b, reverse, turns, grants)
                    row["fill"] = fill
                    assert cases.setdefault(f"{k}/{n}/{u}", row) == row
    seen = {u for row in cases.values() for k in ("paid", "books") for u in row[k]}
    chart = {u: [bank.near[int(u)].tolist(), bank.priority[int(u)].tolist()] for u in seen}
    return dict(cases=cases, chart=chart, sink=bank.a.sink)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true", help="Create a missing archive.")
    parser.add_argument("--reroute", action="store_true", help="Change the feeder and the arc.")
    args = parser.parse_args()
    if not __debug__:
        sys.exit("Enable assertions.")
    W["archive"](acquire(args.reroute), "reroute" if args.reroute else "arc", args.record)
