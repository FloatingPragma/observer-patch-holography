"""Replay the bounded 1486 preparation in the native reference implementation."""

from dataclasses import replace
from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
P = run_path(str(HERE / "plan.py"))
N = run_path(str(HERE.parents[1] / "run.py"))["N"]
OUT = HERE / "books.json.gz"
IDS = list(P["IDS"])


def apparatus(pr):
    N["SITES"][202] = IDS[:-1]
    a, sites = N["setup"](202, pr, "long", [40], 1486)
    assert sites == IDS and tuple(a.hand[IDS]) == P["FIRST"]
    assert tuple(map(tuple, a.near[IDS].tolist())) == P["NEAR"]
    assert all(
        tuple(j for j in a.priority[u] if j >= 0) == order
        for u, order in P["slots"](pr).items()
    )
    stock = a.stock.copy()
    stock[IDS] = 1
    stock[19] += P["BUDGET"]
    stock[40] += P["BUDGET"]
    return replace(a, stock=stock, sources=[19, 40])


def native(a, plan, pair, grants, rev):
    stock = a.stock.copy()
    for u in plan:
        stock[u] += 1
    b = N["reserve"](N["Settlement"](replace(a, stock=stock)), P["costs"](pair))
    end = 2 * P["TURNS"]
    b.advance(limit=grants[0][0], reverse=rev)
    for (t, who), (next_t, _) in zip(grants, grants[1:] + [(end, [])], strict=True):
        assert b.progress[0] == t
        N["advance_reserved"](b, who, limit=next_t - t, reverse=rev)
    assert b.progress[0] == end and not b.settled and not b.remaining
    log = sorted(
        [int(u), int(n)]
        for (u, n), payments in b.funding_log.items()
        for amount in payments
        if amount == 1
    )
    return tuple(b.words(u).tobytes() for u in IDS), log


def trials(pr):
    a = apparatus(pr)
    for plan in P["plans"]():
        for pair in P["COMMANDS"]:
            expected, grants = P["simulate"](plan, pair, pr)
            books, log = native(a, plan, pair, grants, False)
            assert (books, log) == native(a, plan, pair, grants, True)
            assert (
                expected == books
                and P["triggers"](books, pr, pair) == log
                and len(log) == 10
            )
            yield [pr, plan, pair, log, [b.hex() for b in books]]


def main(record):
    data = []
    for pr in (False, True):
        for j, test in enumerate(trials(pr), 1):
            data.append(test)
            if j % 400 == 0:
                print(pr, j, flush=True)
    raw = json.dumps(data, separators=(",", ":")).encode()
    if record:
        with OUT.open("xb") as f:
            f.write(compress(raw, compresslevel=5, mtime=0))
    assert raw == decompress(OUT.read_bytes())
    print(len(data), sha256(raw).hexdigest())


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates once.")
    main("--record" in sys.argv)
