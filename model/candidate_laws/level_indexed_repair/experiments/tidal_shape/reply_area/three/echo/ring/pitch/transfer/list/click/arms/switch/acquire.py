"""Native alternating service with two registrations. Keep both funded clocks live."""

from dataclasses import replace
from gzip import compress, decompress
from hashlib import sha256
from pathlib import Path
from runpy import run_path
from collections import Counter
import json
import sys

HERE = Path(__file__).resolve().parent
K = run_path(str(HERE / "protocol.py"))
R = run_path(str(HERE.parent / "register.py"))
A, N, SWAP = R["A"], R["N"], R["SWAP"]
IDS = K["IDS"]
OUT = HERE / "books.json.gz"


def take(a, p, gates, observer, reverse):
    stock = a.stock.copy()
    for u in p:
        stock[u] += 1
    reg, idx = SWAP(replace(a, stock=stock), observer, 19)
    assert reg.bea == idx[19] and idx[observer] == 0
    assert all(reg.address(idx[u]) == a.address(u) for u in IDS)
    b = N["Settlement"](reg)
    if gates:
        b = N["reserve"](b, dict(Counter(int(idx[u]) for _, who in gates for u in who)))
    cuts = {}
    for t, who in gates + [(2 * K["TURNS"], [])]:
        b.advance(limit=t - int(b.progress[0]), reverse=reverse)
        assert b.progress[0] == t and not b.settled
        if not who:
            break
        cuts[t] = [int(b.credit[idx[u]] + b.debit[idx[u]]) for u in IDS]
        N["advance_reserved"](b, [int(idx[u]) for u in who], limit=0, reverse=reverse)
    words = tuple(b.words(idx[u]).tobytes() for u in IDS)
    reports = [
        b.front[i, : int(b.credit[idx[u]])].tolist()
        for i, u in enumerate((observer, 19))
    ]
    if gates:
        assert not b.remaining
        log = sorted(
            (int(u), int(n))
            for (u, n), pay in b.funding_log.items()
            for x in pay
            if x == 1
        )
        assert log == sorted(
            (int(idx[u]), cuts[t][IDS.index(u)]) for t, who in gates for u in who
        )
    return words, list(cuts.values()), reports


def records():
    for pr in (False, True):
        a = A["apparatus"](pr)
        for p in K["OPEN"]:
            for route in K["ROUTES"]:
                pred, gates = K["simulate"](p, route, pr)
                heads = {}
                for u in (8, 40):
                    b, cuts, m = take(a, p, gates, u, False)
                    assert take(a, p, gates, u, True) == (b, cuts, m)
                    assert b == pred
                    heads[u] = m
                yield [pr, p, route, [w.hex() for w in b], cuts, heads]


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates once.")
    rows = list(records())
    data = json.dumps(rows, separators=(",", ":")).encode()
    if sys.argv[1:]:
        with OUT.open("xb") as f:
            f.write(compress(data, mtime=0))
    assert data == decompress(OUT.read_bytes())
    print(len(rows), sha256(data).hexdigest())
