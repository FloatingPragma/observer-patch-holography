"""Test the first contrast on all forward choices of the two relays."""

from dataclasses import replace
from gzip import compress, decompress
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
BASE = run_path(str(HERE / "acquire.py"))
N, P = BASE["N"], BASE["P"]


def courses():
    for n, s in ((2, 49), (202, 19)):
        graph = N["prepare"](n, seed=1477).near.tolist()
        for a in graph[P]:
            if a == s:
                continue
            for x in graph[a]:
                if x == P:
                    continue
                for t in graph[x]:
                    if t != a:
                        yield n, s, [P, a, x, t]


def pulses(row, reverse):
    ids = row["sites"]
    N["SITES"][row["level"]] = ids[:-1]
    a, sites = N["setup"](row["level"], row["priority"], "long", [ids[-1]], 1477)
    assert sites == ids
    a.stock[ids] = 1
    a.hand[ids] = row["hands"]["exit"]
    setup = replace(a, sources=[P])
    bank = N["Settlement"](setup).advance(reverse=reverse)
    assert bank.settled
    paid = 0
    rounds = []
    previous = [b""] * len(ids)
    while paid < 5:
        assert len(rounds) < 24
        grant = {P: 1}
        bank = N["reserve"](bank, grant)
        N["advance_reserved"](bank, grant, reverse=reverse)
        assert bank.settled and not bank.remaining
        logs = [bank.words(i).tobytes() for i in ids]
        assert all(new.startswith(old) for new, old in zip(logs, previous, strict=True))
        tail = [new[len(old) :].hex() for new, old in zip(logs, previous, strict=True)]
        rounds.append(tail)
        paid = logs[1].count(a.near[P].tolist().index(ids[2]))
        previous = logs
    assert paid == 5
    return rounds


def check(record):
    results = []
    for n, s, path in courses():
        for priority in (False, True):
            row = BASE["measure"](n, s, path, [], priority)
            row["grants"] = pulses(row, False)
            assert row["grants"] == pulses(row, True)
            results.append(row)
    path = HERE / "pulses.json.gz"
    raw = json.dumps(results, sort_keys=True, separators=(",", ":")).encode()
    if record:
        with path.open("xb") as f:
            f.write(compress(raw, compresslevel=6, mtime=0))
    assert decompress(path.read_bytes()) == raw
    print(
        len(results),
        "two-relay comparisons and their prompts match under both traversals",
    )


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. Optional --record writes once.")
    check(bool(sys.argv[1:]))
