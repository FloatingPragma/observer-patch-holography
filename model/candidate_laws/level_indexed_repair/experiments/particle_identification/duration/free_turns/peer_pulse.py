"""Acquire signed replies to a choice of three pulse credits on the settled bank."""

import argparse
import gzip
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
S = run_path(str(HERE / "peer_scale.py"))


def settings(n, d, k, *, original=False):
    first = [221, 176, 223, 180, 141, 112, 81] if original else [221, 176, 137, 104, 75]
    left = first + [54, 33, 52, *S["visit"](52, S["LEFT"][:n]), 35, 18, 7, 16, 7]
    s = 0 if original else max(0, k-5)
    right = [178, 139, 106, 143, 174]
    if not s and not original:
        right += [135, 100, 71]
    else:
        right += [219, 264, 215] if s in (2, 4, 5) else [135]
        right += [170, 131]
        if s >= 3:
            right += [168, 133, 98, 69]
        right += [96, 71]
        if s == 5:
            right += [100, 71]
    branch = (50, 73, 48, 102, 77)
    right += [46, 31, *S["visit"](31, branch[:k]), 14, 29, 16]
    doors = dict(S["first_exits"](left, right))
    doors.update({178: (139, 221, 225)[d], 56: 83, 225: 274})
    if original:
        doors.update({137: 176, 102: 137})
    else:
        doors.update({221: 178, 81: 54})
    return tuple(doors.items())


def trials():
    for k in range(11):
        for i in range(3):
            for d in range(3):
                yield f"{k}/{i}/{d}", settings(1+k+i, d, k), 221, 5
    for k in (0, 2):
        yield f"original/{k}", settings(k+3, 2, k, original=True), 221, 9
    local = [7, 16, 33, 52, *S["visit"](52, S["LEFT"]), 35, 18, 7]
    turns = dict(S["first_exits"]([81, 54], local))
    turns[56] = 83
    yield "near", tuple(turns.items()), 0, 57


def common():
    for s in range(5):
        for j in range(9):
            if j+s == 12:
                continue
            for i in range(2):
                for d in range(2):
                    doors = dict(S["mount"](1+j+s+i, j, s, memory=True))
                    doors.update({221: 178, 178: (221, 225)[d], 225: 274, 56: 83})
                    yield f"{j}/{s}/{i}/{d}", tuple(doors.items()), 221, 4


def acquire(campaign):
    cases = {}
    for bank, reverse in S["W"]["S"]["openings"]():
        for key, turns, home, dose in campaign():
            row = S["LAB"]["run"](bank, reverse, turns, ((home, dose),))
            assert cases.setdefault(key, row) == row
    seen = {u for row in cases.values() for k in ("paid", "books") for u in row[k]}
    chart = {u: [bank.near[int(u)].tolist(), bank.priority[int(u)].tolist()] for u in seen}
    return dict(cases=cases, chart=chart, sink=bank.a.sink)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true", help="Create a missing archive.")
    parser.add_argument("--common", action="store_true", help="Start both arms on one receipt.")
    args = parser.parse_args()
    if not __debug__:
        raise SystemExit("Enable assertions.")
    data = acquire(common if args.common else trials)
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / ("peer_common.json.gz" if args.common else "peer_pulse.json.gz")
    if args.record:
        with path.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print("Both service orders agree.", sha256(path.read_bytes()).hexdigest())
