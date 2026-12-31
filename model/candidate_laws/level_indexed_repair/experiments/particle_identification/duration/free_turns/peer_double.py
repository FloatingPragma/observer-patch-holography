"""Compare two returns from 174 at 178. No intervention follows the opening."""

import argparse
import gzip
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE / "peer_pulse.py"))
S = LAB["S"]
Q = S["LAB"]["Q"]

# Each selected branch is visited on the way out and back.
CHILDREN = {
    264: (215, 319), 215: (260,), 260: (213, 315), 213: (262,),
    262: (217, 317), 217: (172, 266), 172: (211,), 211: (166, 258),
    166: (209,), 209: (164, 256), 164: (205,), 205: (160, 252), 160: (203,),
}
SELECT = (215, 260, 213, 262, 217, 172, 211, 258, 266, 317, 315, 319,
          166, 209, 256, 164, 205, 252, 160, 203)


def visit(u, active):
    for v in CHILDREN.get(u, ()):
        if v in active:
            yield v
            yield from visit(v, active)
            yield u


def turns(j, m):
    left = [176, 221, 176, 223, 180, 141, 112, 81, 54, 33, 52]
    left += [*S["visit"](52, S["LEFT"][:j]), 35, 18, 7, 16, 7]
    short = [44, 67, 44, 69, 98, 133, 168, 131, 170, 135, 174]
    right = [178, 221, 178, 139, 106, 143, 174, 135, 100, 71, 46, 31]
    right += [*S["visit"](31, S["RIGHT"][:j]), 14, 29, 16]
    outer = [174, 219, 264, *visit(264, SELECT[:m]), 219, 268, 229, 182, 225, 178]
    assert len(outer) == 9 + 2*m
    doors = dict(S["first_exits"](left, short, right, outer))
    doors.update({221: 178, 56: 83})
    return tuple(doors.items())


def measure(bank, reverse, j, m, mode):
    # This empty contact must be funded before it can return a payment.
    supplied = Q["reserve"](bank, {266: 1})
    assert supplied.stock[266] == 0
    grant = Q["admit"](supplied, 266, 1)
    assert supplied.stock[266] == 1
    settings = dict(turns(j, m))
    if mode != "first":
        settings[44] = 69
    funds = ((264, 1),) if mode == "solo" else ((221, 3), (44, 1))
    row = S["LAB"]["run"](supplied, reverse, tuple(settings.items()), funds)
    row["fill"] = [grant]
    return row


def acquire(move):
    cases = {}
    for bank, reverse in S["W"]["S"]["openings"]():
        for mode in (("fast", "solo") if move else ("first",)):
            for j in ((7,) if mode == "solo" else range(5, 9)):
                for m in range(17, 21):
                    key = f"solo/{m}" if mode == "solo" else f"{j}/{m}"
                    row = measure(bank, reverse, j, m, mode)
                    assert cases.setdefault(key, row) == row
    seen = {u for row in cases.values() for k in ("paid", "books") for u in row[k]}
    chart = {u: [bank.near[int(u)].tolist(), bank.priority[int(u)].tolist()] for u in seen}
    return dict(cases=cases, chart=chart, sink=bank.a.sink)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true", help="Create a missing archive.")
    parser.add_argument("--move", action="store_true", help="Shorten the feeder and release 264 alone.")
    args = parser.parse_args()
    if not __debug__:
        sys.exit("Enable assertions.")
    data = acquire(args.move)
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / ("peer_move.json.gz" if args.move else "peer_double.json.gz")
    if args.record:
        with path.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print(len(data["cases"]), "openings agree in both orders.", sha256(path.read_bytes()).hexdigest())
