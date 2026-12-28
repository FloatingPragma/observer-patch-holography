"""Run continuous true-echo and matched-pilot windows at a common caller."""

from argparse import ArgumentParser
from array import array
from collections import Counter
import gzip
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from acquire_pilots import (  # noqa: E402
    CALLER,
    FAR,
    Settlement,
    advance_reserved,
    archive,
    checkpoint,
    grants,
    pay,
    prepare,
    reserve,
    settle,
    since,
)  # noqa: E402

TURNS = 16
CONFIGS = {"both": (26, 30), "left": (26,), "right": (30,)}


def train(source, active, early):
    enrolled = {near: FAR[near] for near in active}
    enrolled.update({far: near for near, far in list(enrolled.items())})
    padding = {
        h: (source.near[h].tolist().index(dest) - int(source.hand[h])) % 3
        for h, dest in enrolled.items()
    }
    budget = Counter(padding)
    budget[CALLER] = 3 * TURNS
    for near in active:
        budget[near] += TURNS
        budget[FAR[near]] += 2 * TURNS
    bank = reserve(source, budget)
    initial = checkpoint(bank)
    marks = []

    def emit(h):
        dest = int(bank.near[h, int(bank.hand[h])])
        pay(bank, array("i", [h]))
        return dest

    def grant_issue(h):
        assert int(bank.stock[h]) == 1
        v = int(bank.credit[h] + bank.debit[h])
        advance_reserved(bank, {h: 1}, limit=0)
        assert bank.funding_log[h, v][-1] == 1
        marks.append([h, v])
        return emit(h)

    for h, number in padding.items():
        for _ in range(number):
            grant_issue(h)
    # A primer can leave stock at its paired home when the preparatory arms
    # interact. Preparing only until pointing at the opposite home excludes that.
    assert all(bank.stock[h] == 1 for h in enrolled)
    prep = since(bank, initial)
    prepmarks = marks.copy()
    marks.clear()
    first = checkpoint(bank)
    advance_reserved(bank, {CALLER: 3 * TURNS}, limit=0)
    for _ in range(3 * TURNS):
        near = emit(CALLER)
        if near not in active:
            continue
        far = emit(near)
        assert far == FAR[near]
        if early:
            assert grant_issue(near) not in enrolled and int(bank.stock[near]) == 1
        assert emit(far) == near
        dest = emit(near)
        if early:
            assert dest == CALLER
        else:
            assert dest not in enrolled and dest != CALLER
            assert grant_issue(near) == CALLER
        for _ in range(2):
            assert grant_issue(far) not in enrolled
    assert not bank.remaining
    for h, dest in enrolled.items():
        assert int(bank.near[h, bank.hand[h]]) == dest and int(bank.stock[h]) == 1
    assert int(bank.stock.sum() - source.stock.sum()) == sum(budget.values())
    return dict(prep=prep, prepMarks=prepmarks, words=since(bank, first), marks=marks)


def acquire():
    result = {}
    pairs = [(0, 3), (2, 9), (4, 13), (6, 1)]
    for seed in (1501, 1502):
        cold = Settlement(
            prepare(202, seed=seed, stock=4, reverse_priority=True)
        ).advance()
        stored = archive(seed)
        for m in range(16):
            st = settle(cold, grants(m, pairs, "location"))
            assert (
                since(st, checkpoint(cold))
                == stored["modes"]["location"]["runs"][str(m)]["words"]
            )
            result[f"{seed}/{m}"] = {
                config: {
                    label: train(st, active, early)
                    for label, early in (("early", True), ("late", False))
                }
                for config, active in CONFIGS.items()
            }
    return result


if __name__ == "__main__":
    p = ArgumentParser(description=__doc__)
    p.add_argument("--record", action="store_true")
    opts = p.parse_args()
    if not __debug__:
        p.error("Enable assertions")
    raw = json.dumps(acquire(), sort_keys=True, separators=(",", ":")).encode()
    dest = HERE / "serial-books.json.gz"
    if opts.record:
        dest.write_bytes(gzip.compress(raw, mtime=0))
    assert gzip.decompress(dest.read_bytes()) == raw
    print("192 serial return windows rebuilt.")
