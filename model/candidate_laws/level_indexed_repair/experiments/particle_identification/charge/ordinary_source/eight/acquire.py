"""Eight actual serial deposits on a continuous native bank with its original books."""

from pathlib import Path
from runpy import run_path
import gzip
import json
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
SOURCE = run_path(str(HERE.parent / "acquire.py"))
SPHERE = run_path(str(HERE.parents[2] / "energy/recoil/sphere.py"))
A5, U5, B5 = 4544, 4385, 8384
A, U, B = 33358363, 33358366, 33358361


def prepared(level, sharp):
    measure = run_path(str(HERE / "read.py"))
    source = A if level == 202 else A5
    prescribed = measure["opening"](level) if sharp else {}
    if level == 5:
        a = SOURCE["prepare"](5, placement=1, seed=87491, stock=1)
        a.hand.fill(0)
        for u, k in prescribed.items():
            a.hand[u] = k
        return a
    hand = {}
    seen = set()
    for j in range(8):
        position = source
        while not SPHERE["drain"](position // 2):
            seen.add(position)
            k = hand.get(position)
            if k is None:
                k = prescribed.get(position, 0)
            hand[position] = (k + 1) % 3
            position = SPHERE["chart"](position)[k]
    a = SPHERE["native_map"](seen)
    for i in range(a.sink):
        a.hand[i] = prescribed.get(2 * a.names[i // 2] + i % 2, 0)
    return a


def run(a, donor):
    loc = 2 * a.names.index(donor // 2) + donor % 2

    def name(i):
        return 2 * int(a.names[i // 2]) + int(i % 2)

    bank = SOURCE["Settlement"](a).advance()
    assert bank.settled and np.array_equal(bank.stock[:-1], a.active[:-1].astype(int))
    opening = int(bank.debit.sum())
    old_sum = bank.debit.copy()
    bank.advance()
    assert np.array_equal(bank.debit, old_sum)
    bank = SOURCE["reserve"](bank, [loc] * 8)
    rows = []
    for _ in range(8):
        issued, received, hand, sink = (
            bank.debit.copy(),
            bank.credit.copy(),
            bank.hand.copy(),
            int(bank.stock[-1]),
        )
        SOURCE["advance_reserved"](bank, [loc])
        assert bank.settled and np.array_equal(
            bank.stock[:-1], a.active[:-1].astype(int)
        )
        assert bank.stock[-1] == sink + 1
        touched = np.flatnonzero(bank.debit + bank.credit != issued + received)
        rows.append(
            {
                name(i): [
                    int(hand[i]),
                    int(issued[i]),
                    int(received[i]),
                    bank.words(i)[issued[i] + received[i] :].tobytes().hex(),
                ]
                for i in touched
            }
        )
    return dict(opening_issues=opening, shots=rows)


if __name__ == "__main__":
    assert __debug__ and sys.argv[1:] in ([], ["--record"])
    raw = {
        "5/ordinary": run(SOURCE["prepare"](5, placement=1, seed=87491, stock=4), A5),
        "202/zero": run(prepared(202, False), A),
        "202/sixth": run(prepared(202, True), A),
        "5/sixth": run(prepared(5, True), A5),
    }
    path = HERE / "books.json.gz"
    data = json.dumps(raw, separators=(",", ":"), sort_keys=True).encode()
    if not path.exists() and sys.argv[1:]:
        path.write_bytes(gzip.compress(data, mtime=0))
    assert gzip.decompress(path.read_bytes()) == data
