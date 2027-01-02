"""Run the frozen door settings through native settlement."""
from dataclasses import replace
from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1]))
from engine import Settlement
from opening import prepare

books_at_cut = run_path(str(HERE / "acquire_fork.py"))["books_at_cut"]
D = run_path(str(HERE / "doors.py"))
O = D["O"]


def measure(start, excluded, rev, reverse, units):
    stock = start.stock.copy()
    stock[O] = units
    bank = Settlement(replace(start, stock=stock))
    while bank.credit[O] < 4 - units:
        assert not bank.settled
        bank.advance(limit=1, reverse=reverse)
    rows = books_at_cut(bank, excluded, rev)
    bank.advance(reverse=reverse)
    assert bank.settled
    return rows, bank.words(O)[:4].tobytes().hex()


def collect(near):
    links, hands, sink, excluded, _ = D["F"]["opening"]()
    results = []
    for rev in (False, True):
        start = prepare(4, 0, stock=1, seed=1477, reverse_priority=rev)
        assert [0, start.bea, *start.sources] == excluded and start.sink == sink
        assert np.flatnonzero(start.active).tolist() == sorted(links)
        assert all(tuple(start.near[u]) == links[u] and start.hand[u] == hands[u] for u in links)
        cases = []
        for key, command in D["commands"](near):
            hand = start.hand.copy()
            for u, d in command.items():
                hand[u] = d
            a = replace(start, hand=hand)
            row = [key]
            for units in (2, 3):
                answer = measure(a, excluded, rev, False, units)
                assert answer == measure(a, excluded, rev, True, units)
                row.extend(answer)
            cases.append(row)
        print(rev, len(cases), flush=True)
        results.append(cases)
    return results


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--near", action="store_true", help="use the short control routes")
    parser.add_argument("--record", action="store_true", help="create only an absent archive")
    args = parser.parse_args()
    if not __debug__:
        raise SystemExit("Enable assertions.")
    data = json.dumps(collect(args.near), separators=(",", ":")).encode()
    file = HERE / ("near.json.gz" if args.near else "ring.json.gz")
    if args.record:
        with file.open("xb") as target:
            target.write(compress(data, mtime=0))
    assert data == decompress(file.read_bytes())
    print(len(data), sha256(data).hexdigest())
