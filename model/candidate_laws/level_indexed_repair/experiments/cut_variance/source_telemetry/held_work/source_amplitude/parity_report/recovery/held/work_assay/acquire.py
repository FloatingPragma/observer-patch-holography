"""Test an independent work payment after each held source clearing."""

from argparse import ArgumentParser
from array import array
from collections import Counter
import gzip
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent.parent))
from acquire_code import (  # noqa: E402
    Settlement,
    advance_reserved,
    checkpoint,
    grants,
    pay,
    prepare,
    reserve,
    settle,
    since,
)
from acquire import switches  # noqa: E402

GATES = (15, 30)
MARKERS = (15, 30, 28, 51)
MODES = {
    "off": (),
    "two": (2,),
    "seven": (7,),
    "both": (2, 7),
    "reverse": (7, 2),
    "hold": (2,),
}


def method(source, starts, hold_tasks):
    budget = Counter({h: 2 for h in MARKERS})
    budget.update(starts)
    bank = reserve(source, budget)
    start = checkpoint(bank)
    advance_reserved(bank, MARKERS, limit=0)
    # A marker brings no service entitlement during the flight. Only this new
    # pilot surplus is enabled until it reaches a mounted gate or the absorber.
    for home in starts:
        advance_reserved(bank, [home], limit=0)
        actions = array("i")
        h = home
        hand = bank.hand.copy()
        while h < bank.a.sink and h not in GATES:
            actions.append(h)
            v = int(bank.near[h, hand[h]])
            hand[h] = (hand[h] + 1) % 3
            h = v
        pay(bank, actions)
    probe = since(bank, start)
    caught = [int(bank.credit[h] - source.credit[h]) for h in GATES]
    assert all(bank.stock[h] == 2 + n for h, n in zip(GATES, caught, strict=True))
    middle = checkpoint(bank)
    if not hold_tasks:
        for h, count in zip(GATES, caught, strict=True):
            pay(bank, array("i", [h]) * count)
    tasks = since(bank, middle)
    end = checkpoint(bank)
    advance_reserved(bank, MARKERS, limit=0)
    marks = {}
    for h in MARKERS:
        dates = []
        for (u, version), deposits in sorted(bank.funding_log.items()):
            old = source.funding_log.get((u, version), ())
            if u == h:
                dates.extend([version] * (len(deposits) - len(old)))
        assert dates == [int(start[h]), int(end[h])]
        marks[str(h)] = dates
    held = {
        str(h): int(bank.stock[h] - source.stock[h])
        for h in range(bank.a.sink + 1)
        if bank.stock[h] != source.stock[h]
    }
    bank.advance()
    assert bank.settled and not bank.remaining
    assert (bank.stock[bank.a.active] == source.stock[bank.a.active]).all()
    assert int(bank.stock[-1] - source.stock[-1]) == sum(budget.values())
    return dict(
        probe=probe, tasks=tasks, marks=marks, held=held, clear=since(bank, end)
    )


def acquire():
    previous = json.loads(gzip.decompress((HERE.parent / "books.json.gz").read_bytes()))
    result = {}
    for seed in (1502, 1503):
        cold = Settlement(
            prepare(202, seed=seed, stock=4, reverse_priority=True)
        ).advance()
        pairs = switches(cold)
        assert pairs == [(0, 3), (2, 9), (4, 13), (6, 1)]
        cases, source_words = {}, {}
        for m in range(16):
            source = settle(cold, grants(m, pairs, "location"))
            words = since(source, checkpoint(cold))
            if seed == 1502:
                assert previous["modes"]["location"]["runs"][str(m)]["words"] == words
            else:
                source_words[str(m)] = words
            for key, starts in MODES.items():
                if seed == 1503 and key not in ("two", "seven"):
                    continue
                cases[f"{m}/{key}"] = method(source, starts, key == "hold")
        result[str(seed)] = dict(cases=cases, sink=cold.a.sink)
        if seed == 1503:
            result[str(seed)]["sourceWords"] = source_words
            result[str(seed)]["sites"] = {
                str(h): dict(
                    near=cold.near[h].tolist(),
                    priority=cold.priority[h].tolist(),
                    sent=cold.sent[h].tolist(),
                    hand=int(cold.hand[h]),
                    credit=int(cold.credit[h]),
                    debit=int(cold.debit[h]),
                )
                for h in range(cold.a.sink)
                if cold.a.active[h]
            }
    return result


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    opts = parser.parse_args()
    if not __debug__:
        parser.error("Enable assertions")
    raw = json.dumps(acquire(), sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if opts.record:
        path.write_bytes(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print(
        "96 primary local work assays and 32 held-opening single-pilot trials verified natively."
    )
