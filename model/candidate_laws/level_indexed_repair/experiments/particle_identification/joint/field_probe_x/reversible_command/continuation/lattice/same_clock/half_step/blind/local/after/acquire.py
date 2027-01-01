"""Fund a settled star, then a single batch at N under ordinary service."""

from gzip import compress, decompress
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
from runpy import run_path
import sys
import numpy as np

HERE = Path(__file__).resolve().parent
LAW = (HERE.parents[11] / "continuation.py").resolve()
sys.path.insert(0, str(LAW.parent))
C = run_path(str(LAW))
F = run_path(str(HERE.parents[3] / "peer/free_release/acquire.py"))
N, W, P, Z = F["CREW"]
OUT = HERE / "books.json.gz"


def capture(b, chart):
    words, marks, lost = F["capture"](b, chart)
    assert not b.mask.any()
    return dict(lost=lost, words=words, w=marks, n=b.front[0, : b.credit[0]].tolist())


def issue(b, funds, reverse, now=False):
    c = C["reserve"](b, funds)
    C["advance_reserved"](c, funds, limit=0, reverse=reverse)
    if now:
        while not c.debit[0]:
            c.advance(limit=1, reverse=reverse)
            assert not c.settled
        assert c.debit[0] == 1 and c.stock[c.a.bea] == 2
    else:
        c.advance(reverse=reverse)
        assert c.settled
    return c


def panel(width, sense, turn):
    a = F["opening"](width, sense, (0, 0, 2, 2), exterior=0, load=(1, 1, 1, 1))
    _, ids = F["mesh"](width, sense)
    chart = {}

    def physical(i):
        return 2 * a.names[i // 2] + i % 2

    first = {}
    for u in (W, P, Z):
        for i in a.near[ids[u]]:
            if i == 0:
                continue
            a.hand[i] = (list(a.near[i]).index(ids[u]) + turn) % 3
            first[str(physical(i))] = int(a.hand[i])
    base = C["Settlement"](a).advance()
    assert base.settled and not base.credit.any()
    records = {}
    stocks = {}
    for bits, order in product(("00", "01", "10", "11"), ("PZ", "ZP")):
        key = bits + "/" + order
        funds = {}
        for u, bit in zip((P, Z), bits, strict=True):
            i = ids[u]
            funds["P" if u == P else "Z"] = (
                i if bit == "1" else int(a.near[i, a.hand[i]])
            )
        start = base
        for c in order:
            start = issue(start, {funds[c]: 1}, sense < 0)

        def do(now):
            return issue(start, {ids[W]: 2}, sense < 0, now)

        rows = {}
        for now in (False, True):
            b = do(now)
            label = "issue" if now else "settled"
            assert np.array_equal(stocks.setdefault(label, b.stock.copy()), b.stock)
            rows[label] = capture(b, chart)
            for size in (4, 6):
                child = issue(b, {ids[N]: size}, sense < 0)
                assert np.array_equal(
                    stocks.setdefault(
                        (size, bits if size == 4 else ""), child.stock.copy()
                    ),
                    child.stock,
                )
                rows[label + str(size)] = capture(child, chart)
        records[key] = rows
    return dict(chart=chart, exterior=first, records=records)


def acquire():
    result = {}
    for turn in (-1, 1):
        left, right = (panel(*mount, turn) for mount in F["MOUNTS"])
        assert left == right
        result[str(turn)] = left
        print(turn, flush=True)
    return json.dumps(result, sort_keys=True, separators=(",", ":")).encode()


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates once.")
    raw = acquire()
    if sys.argv[1:]:
        with OUT.open("xb") as f:
            f.write(compress(raw, compresslevel=9, mtime=0))
    assert raw == decompress(OUT.read_bytes())
    print(sha256(raw).hexdigest())
