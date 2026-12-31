"""Compare a short return at 215 with two separately triggered releases at 52."""

import argparse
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
LAB = S["LAB"]
SHORT = (215, 260, 315, 319)


def mounting(n):
    left = [33, 52, *S["visit"](52, S["LEFT"][:n]), 35, 18, 7, 16, 29, 14, 31, 50, 77, 106]
    right = [264, *D["visit"](264, SHORT), 219, 268, 229, 182, 225, 178, 221, 178, 139, 106]
    return ((170, 135), (56, 83), (106, 143)) + S["first_exits"](left, right)


def run(bank, reverse, settings, first, trigger, second):
    reserve = {u: 2 for u, _ in settings}
    for u in (first, second, 12):
        reserve[u] = reserve.get(u, 0)+1
    b = Q["reserve"](bank, reserve)
    paid, actions = LAB["S"]["turn"](b, settings)
    assert np.array_equal(b.stock[:b.a.sink], bank.stock[:bank.a.sink])
    cut = b.credit+b.debit
    grants = [Q["admit"](b, first, 1)]
    prefix = LAB["wait_for"](b, cut, trigger, reverse) if trigger else {}
    grants.append(Q["admit"](b, second, 1))
    b.advance(reverse=reverse)
    assert b.settled and max(b.stock[:b.a.sink]) <= 1
    return dict(paid=paid, actions=actions, grants=grants, prefix=prefix, books=Q["words"](b, cut))


def acquire():
    cases = {}
    for bank, reverse in LAB["S"]["openings"]():
        for n in (1, 2, 3, 4, 5):
            for name, first, trigger, second in (
                ("last", 264, (260, 215), 33),
                ("first", 264, (264, 215), 33),
                ("other", 33, (33, 52), 264),
                ("both", 264, None, 33),
            ):
                row = run(bank, reverse, mounting(n), first, trigger, second)
                assert cases.setdefault(f"{n}/{name}", row) == row
    seen = {u for row in cases.values() for k in ("paid", "books") for u in row[k]}
    chart = {u: [bank.near[int(u)].tolist(), bank.priority[int(u)].tolist()] for u in seen}
    return dict(cases=cases, chart=chart, sink=bank.a.sink)


def archive(data, name, record):
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / f"peer_{name}.json.gz"
    if record:
        with path.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print(len(data["cases"]), "openings agree in both orders.", sha256(path.read_bytes()).hexdigest())


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true", help="Create a missing archive.")
    args = parser.parse_args()
    if not __debug__:
        sys.exit("Enable assertions.")
    archive(acquire(), "window", args.record)
