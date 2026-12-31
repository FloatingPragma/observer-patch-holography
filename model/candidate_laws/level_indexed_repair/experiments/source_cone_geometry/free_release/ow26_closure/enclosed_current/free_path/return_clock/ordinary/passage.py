"""Identify the same passage independently at 33 and from 35's local clock."""

from collections import Counter, defaultdict
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
PAIR = run_path(str(HERE / "read_pair.py"))
PRE = PAIR["PRE"]
load = PRE["load"]


def listen(words):
    """Use just three local books after mounting the clocks."""
    tape = [t % 8 for t in bytes.fromhex(words["2"])]
    begin, stop = tape.index(0), tape.index(4)
    assert begin < stop and set(tape[:begin]) == set(tape[begin+1:stop]) == {3}
    relay = [t % 16 for t in bytes.fromhex(words["33"])]
    hits = [i for i in range(len(relay)) if relay[i:i+3] == [11, 4, 10]]
    assert len(hits) <= 1
    early = relay[:hits[0]].count(4) if hits else None
    remote = sum(t % 16 == 4 for t in bytes.fromhex(words["35"]))
    return stop - begin - 1, early, remote


def remove(words, roster, turns, *, direct=90):
    """Strip equal numbers of paid turns on both sides, checking their marks."""
    remaining = defaultdict(bytearray)
    paid = defaultdict(list)
    received = defaultdict(list)
    for name, tape in words.items():
        h = int(name)
        for tag in bytes.fromhex(tape):
            slot = tag % 8
            assert slot < 6
            if slot < 3:
                u, v = h, roster[h][0][slot]
                journal = paid
            else:
                u, v = roster[h][1][slot-3], h
                journal = received
            limit = {1: direct, 52: turns}.get(u, 0)
            if len(journal[u, v]) >= limit:
                remaining[name].append(tag)
            journal[u, v].append(tag//8)
    assert paid == received
    for h, n in [(1, direct), (52, turns)]:
        for v in roster[h][0]:
            assert len(paid[h, v]) >= n
    return {h: b.hex() for h, b in remaining.items()}


def checked_run(run, previous, roster, live, keep=False):
    turns = run["turns"]
    words = run["words"]
    assert run["refund"] == 3 * int(turns < 48)
    assert 0 < turns <= 48
    stripped = remove(words, roster, turns)
    if live:
        assert stripped == previous["free"]
        assert run["answer"] == previous["answer"]
    else:
        assert not stripped and run["answer"] is None and turns == 48
    book = [t % 8 for t in bytes.fromhex(words["52"])]
    if not keep:
        assert book[:3*turns] == book[:3]*turns and sorted(book[:3]) == [0, 1, 2]
        assert turns == 48 or book[3*turns] >= 3
    if live:
        return listen(words)


def contains(route):
    return any(route[k:k+3] == [16, 33, 54] for k in range(len(route)))


def check():
    raw = load(HERE / "passage.json.gz")
    paired = load(HERE / "paired.json.gz")
    _, roster, sink, _, _ = PRE["setup"](PRE["KEY"], 3, 96)
    assert raw.keys() == paired.keys()
    offsets, gaps = Counter(), Counter()
    prior = missed = 0
    for key, row in raw.items():
        old = paired[key]
        assert row["prep"] == old["prep"]
        checked_run(row["0"], old, roster, False)
        a, b = [checked_run(row[k], old, roster, True) for k in ("7", "13")]
        legs = [PAIR["read_path"](h, PAIR["SIGNAL"]["strip"](t), roster, sink)[0]
                for h, t in zip(map(int, key.split("/")), row["prep"], strict=True)]
        flight = PAIR["read_path"](2, PAIR["SIGNAL"]["strip"](old["free"]), roster, sink)[0]
        path = flight[:flight.index(2, 1)+1]
        assert a[0] == b[0] == len(path)//2
        if not contains(path):
            assert a[1:] == b[1:] == (None, 48) and 52 not in path
            prior += any(contains(t) for t in legs)
            missed += 1
            continue
        assert not any(contains(t) for t in legs)
        i, j = path.index(33), path.index(52)
        assert i % 2 and not j % 2 and path[i-1:i+2] == [16, 33, 54]
        assert b[1]-a[1] == b[2]-a[2] == 6
        assert a[2]-a[1] == b[2]-b[1] == (j-i+1)//2
        offsets[a[2]-j//2] += 1
        gaps[a[2]-a[1]] += 1
    assert (missed, prior) == (53, 46)
    assert gaps == {3: 27, 4: 1, 5: 48, 6: 1, 7: 187}
    assert offsets == {6: 119, 7: 145}
    control = raw["77"]
    assert checked_run(control["7"], paired["77"], roster, True) == (39, 27, 34)
    assert checked_run(control["continue"], paired["77"], roster, True, True) == (53, 27, 34)
    print("Gaps at 35 and 33", gaps, "starting offsets", offsets)
    return gaps


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:]:
        raise SystemExit("Enable assertions and run without arguments.")
    check()
