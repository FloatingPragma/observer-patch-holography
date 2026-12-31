"""Race a two-clock route against a separate signal at 12, through settlement."""

import argparse
import gzip
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
L = run_path(str(HERE / "peer_series.py"))
Q, S = L["Q"], L["S"]
# Two exits at 170. The guide and work routes share no intervening home.
GUIDE = (
    170, 131, 96, 69, 98, 129, 94, 67, 42, 65, 92, 123, 90, 125, 158, 121, 156,
    119, 152, 117, 84, 115, 82, 111, 146, 185, 144, 187, 148, 113, 140, 105, 74,
    55, 80, 109, 78, 53, 32, 17, 28, 49, 72, 51, 30, 15, 4, 13, 26, 45, 66, 43,
    24, 11, 22, 39, 60, 89, 120, 157, 118, 87, 58, 37, 20, 9, 2, 1, 6, 19, 8,
    21, 38, 61, 88, 63, 40, 23, 10, 25, 12,
)
VISITS = ((69, 44), (119, 86), (84, 59), (82, 57), (59, 36), (57, 34))
SUPPLY = (266, 185, 144, 187, 148, 113, 140, 105, 74, 80, 72, 51, 45, 66, 120, 157)


def turns(n, m, r):
    guide = list(GUIDE)
    for u, v in VISITS[:r]:
        i = guide.index(u)+1
        guide[i:i] = [v, u]
    assert len(guide)-1 == 80+2*r
    outer = S["first_exits"](guide[1:])
    inner = ((133, 168),) + L["mounting"](n, m)
    assert not (dict(outer).keys() & dict(inner).keys())
    return inner+outer


def acquire():
    cases = {}
    for bank, reverse in S["W"]["S"]["openings"]():
        b = Q["reserve"](bank, dict.fromkeys(SUPPLY, 1))
        assert all(b.stock[u] == 0 for u in SUPPLY)
        fill = [Q["admit"](b, u, 1) for u in SUPPLY]
        assert all(b.stock[u] == 1 for u in SUPPLY)
        for n in range(10, 14):
            for m in range(17, 21):
                for r, dose in [(i, 2) for i in range(7)] + [(3, 1)]:
                    row = S["LAB"]["run"](b, reverse, turns(n, m, r), ((170, dose),))
                    row["fill"] = fill
                    key = f"{n}/{m}/{r}/{dose}"
                    assert cases.setdefault(key, row) == row
    seen = {u for row in cases.values() for k in ("paid", "books") for u in row[k]}
    chart = {u: [bank.near[int(u)].tolist(), bank.priority[int(u)].tolist()] for u in seen}
    return dict(cases=cases, chart=chart, sink=bank.a.sink)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true", help="Create a missing archive.")
    args = parser.parse_args()
    if not __debug__:
        sys.exit("Enable assertions.")
    raw = json.dumps(acquire(), sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "peer_guide.json.gz"
    if args.record:
        with path.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print("Both service orders agree.", sha256(path.read_bytes()).hexdigest())
