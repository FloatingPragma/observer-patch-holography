"""Vary only the receiver priority and register four pairs on separate native copies."""

from dataclasses import replace
from gzip import compress, decompress
from hashlib import sha256
from itertools import permutations
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
A = run_path(str(HERE / "acquire.py"))
B = run_path(str(HERE / "read.py"))
OUT = HERE / "orders.json.gz"


def collect():
    for index, row in enumerate(B["load"]()):
        pr, pair, hand, first, pulse, source, _, old, _ = row
        if pulse:
            continue
        v, u, far, near = (8, 40, 19, 23) if pair[0] == 10 else (23, 19, 40, 8)
        base = A["A"]["R"]["A"]["apparatus"](pr)
        payers = sorted(B["D"]["P"]["slots"](pr)[v])
        assert B["D"]["P"]["slots"](pr)[u][0] == near
        for order in permutations(payers):
            priority = base.priority.copy()
            priority[v] = order
            lab = replace(base, priority=priority)
            readings = []
            for author, payer in [(v, near)] + [(u, w) for w in payers]:
                reg = (author, payer) if author % 2 == 0 else (payer, author)
                a, idx = A["A"]["R"]["SWAP"](lab, *reg)
                assert idx[reg[0]] == 0 and idx[reg[1]] == a.bea
                assert all(a.address(idx[w]) == lab.address(w) for w in A["IDS"])
                assert list(a.priority[idx[v]]) == [idx[w] for w in order]
                previous = None
                for rev in (False, True):
                    cash = A["prepare"](a, idx, hand, pair, source, rev)
                    got = A["take"](cash, idx, reg, first, far, v, 0, rev)
                    if rev:
                        assert got == previous
                    else:
                        previous = got
                cut, books, marks = got
                assert cut is None
                if not readings:
                    observed = books
                assert books == observed
                readings.append([reg, marks])
            i = A["IDS"].index(v)
            assert all(b == old[k] for k, b in enumerate(observed) if k != i)
            yield [index, order, observed[i], readings]


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. Pass --record to save.")
    rows = list(collect())
    assert len(rows) == 240
    raw = json.dumps(rows, separators=(",", ":")).encode()
    print(len(raw), sha256(raw).hexdigest())
    if "--record" in sys.argv:
        with OUT.open("xb") as f:
            f.write(compress(raw, mtime=0))
    assert raw == decompress(OUT.read_bytes())
