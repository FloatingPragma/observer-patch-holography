"""Record independent purchases and paired first-door interventions."""

from dataclasses import replace
from gzip import compress, decompress
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
N = run_path(str(HERE.parents[1] / "acquire.py"))
P = 8
BUDGET = 65537


def designs():
    for level, s, line, four, leaf, other in (
        (2, 49, [8, 161, 166, 165], [8, 161, 224, 231, 228], 193, [8, 15, 10, 165]),
        (202, 19, [8, 21, 38, 23], [8, 3, 10, 25, 12], 23, [8, 3, 10, 23]),
    ):
        for path in [line[:2], line[:3], line, four, other]:
            yield level, s, path, ([leaf] if path == four else [])


def measure(n, s, path, extras, priority):
    ids = [s] + path + extras
    N["SITES"][n] = ids[:-1]
    a, sites = N["setup"](n, priority, "long", [ids[-1]], 1477)
    assert sites == ids
    books = {}
    hands = {}
    for case in ("buyP", "buyT", "send", "exit"):
        hand = a.hand.copy()
        stock = a.stock.copy()
        stock[ids] = 1
        if case.startswith("buy"):
            source = P if case == "buyP" else path[-1]
            stock[source] += BUDGET
        else:
            source = s
            stock[s] += 300
            for i, j in zip(path, path[1:]):
                hand[i] = a.near[i].tolist().index(j)
            hand[path[-1]] = (
                a.near[path[-1]].tolist().index(path[-2] if case == "send" else a.sink)
            )
        setup = replace(a, stock=stock, hand=hand, sources=[source])
        results = []
        for reverse in (False, True):
            bank = N["Settlement"](setup).advance(reverse=reverse)
            assert bank.settled and all(bank.stock[u] == 1 for u in ids)
            results.append([bank.words(u).tobytes().hex() for u in ids])
        assert results[0] == results[1]
        books[case] = results[0]
        hands[case] = hand[ids].tolist()
    return dict(
        level=n,
        priority=priority,
        sites=ids,
        terminal=path[-1],
        sink=a.sink,
        doors=a.near[ids].tolist(),
        incoming=a.priority[ids].tolist(),
        hands=hands,
        books=books,
    )


def check(record):
    data = [
        measure(*scenario, priority)
        for scenario in designs()
        for priority in (False, True)
    ]
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if record:
        with path.open("xb") as f:
            f.write(compress(raw, compresslevel=6, mtime=0))
    assert decompress(path.read_bytes()) == raw
    print(len(data) * 4, "settlements agree on both traversals")


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. Optional --record writes once.")
    check(bool(sys.argv[1:]))
