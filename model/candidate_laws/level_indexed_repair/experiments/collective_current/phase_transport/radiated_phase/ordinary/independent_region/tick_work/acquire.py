"""Bid on the complete intake containing a fixed receipt of 193823's clock."""

from copy import deepcopy
from dataclasses import replace
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE.parent / "acquire.py"))
U, CLOCK, TICKS = 193823, 193820, (893, 894, 895, 897, 898, 899)


def exposure(a, ids, name, program, reference):
    b = LAB["SETTLE"](a)
    paid = [LAB["PAY"](b, ids[u]) for u, v in program]
    assert all(t and int(t[1]) == v for t, (_, v) in zip(paid, program, strict=True))
    assert paid == reference["payments"]
    i = ids[U]
    number = {v: u for u, v in ids.items()}
    sites = [U, *(number[int(v)] for v in b.near[i])]
    charts = {
        u: [
            [number.get(int(v)) for v in field[ids[u]]]
            for field in (a.near, a.priority)
        ]
        for u in sites
    }
    slot = 3 + charts[U][1].index(CLOCK)
    qualified = {}
    n = 0
    while n < max(TICKS):
        before = len(b.words(i))
        b.advance(limit=1)
        after = len(b.words(i))
        burst = bytes(b.words(i)[before:])
        if slot not in burst:
            continue
        assert burst.count(slot) == 1 and all(v >= 3 for v in burst)
        n += 1
        if n not in TICKS:
            continue
        start = {u: len(b.words(ids[u])) for u in sites}
        exact = before + burst.index(slot) + 1
        assert (
            bytes(b.words(i)[:after]).hex() == reference["books"][str(U)][: 2 * after]
        )
        prices = {}
        for grant in (0, 1):
            cp = deepcopy(b)
            cp.stock[i] += grant
            jobs = []
            while ticket := LAB["PAY"](cp, i):
                jobs.append(ticket)
            assert cp.stock[i] == 1
            prices[grant] = {
                "jobs": jobs,
                "words": {
                    u: cp.words(ids[u])[start[u] :].tobytes().hex() for u in sites
                },
            }
        qualified[n] = dict(exact=exact, start=before, stop=start, prices=prices)
    b.advance()
    assert b.settled
    assert all(
        bytes(b.words(ids[int(u)])).hex() == data
        for u, data in reference["books"].items()
    )
    return dict(
        charts=charts, opening=[int(a.stock[i]), int(a.hand[i])], cuts=qualified
    )


def main():
    archive = json.loads(gzip.decompress((HERE.parent / "books.json.gz").read_bytes()))
    old = archive["ordinary"]["1490"]["arms"]
    a, ids, _ = LAB["mesh"]()
    hands, eligible, _ = LAB["hands"](1490)
    assert all(all(o) for o in eligible)
    a = replace(a, seed=1490, hand=hands)
    left, right = LAB["PATHS"]
    programs = {
        "blank": [],
        "both": left + right,
        "left": left,
        "twoLeft": left[-1:],
        "right": right,
    }
    result = {}
    for name, program in programs.items():
        result[name] = exposure(a, ids, name, program, old[name])
        print(
            name,
            [
                (tick, len(cut["prices"][0]["jobs"]))
                for tick, cut in result[name]["cuts"].items()
            ],
            flush=True,
        )
    raw = json.dumps(result, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "bids.json.gz"
    if sys.argv[1:] and not path.exists():
        with path.open("xb") as out:
            out.write(gzip.compress(raw, mtime=0))
    assert raw == gzip.decompress(path.read_bytes())


if __name__ == "__main__":
    assert __debug__ and sys.argv[1:] in ([], ["--record"])
    main()
