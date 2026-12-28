"""Calibrated reference pulses, ordinary full service, and a remote response."""

from argparse import ArgumentParser
from pathlib import Path
import gzip
import json
import sys

HERE = Path(__file__).resolve().parent
FREE = HERE.parents[1]
sys.path.insert(0, str(FREE))
sys.path.insert(0, str(FREE.parents[1]))
from acquire_beams import (  # noqa: E402
    Settlement,
    advance_reserved,
    checkpoint,
    grants,
    prepare,
    reserve,
    settle,
    since,
)
from source_records import source_archive  # noqa: E402

PAIRS = ((0, 3), (2, 9), (4, 13), (6, 1))

CALLER, REFERENCE = 47, 70
CLOCKS = {13: 24, 51: 72, 1: 6}
PERIODS, REQUEST, ANSWER = 16, 9, 9


def intervals(bank, home, ticker, start):
    raw = bank.words(home)[start:]
    mark = 3 + list(bank.priority[home]).index(ticker)
    closed = []
    arrivals = []
    for value in raw:
        door = int(value) & 7
        if door == mark:
            closed.append(tuple(arrivals))
            arrivals = []
        elif door >= 3:
            arrivals.append(door)
    return closed


def trial(source, target, mode, quiet, reverse=False, answer=ANSWER):
    tick = CLOCKS[target]
    fuel = 3 * (PERIODS + 1)
    stock = {REFERENCE: fuel, tick: fuel, CALLER: REQUEST, target: answer}
    bank = reserve(source, stock)
    start = checkpoint(bank)
    advance_reserved(bank, {REFERENCE: fuel, tick: fuel}, limit=0)
    asked = responded = False
    first = None
    cuts = {}
    while True:
        advance_reserved(bank, limit=1, reverse=reverse)
        home = intervals(bank, CALLER, REFERENCE, start[CALLER])
        away = intervals(bank, target, tick, start[target])
        if mode != "quiet" and home and not asked:
            cuts[str(CALLER)] = int(bank.credit[CALLER] + bank.debit[CALLER])
            advance_reserved(bank, {CALLER: REQUEST}, limit=0)
            asked = True
        if mode in ("reply", "wait", "pass", "reverse") and away and first is None:
            i = len(away) - 1
            if away[i] != quiet[i]:
                first = i + 1
        if (
            mode in ("reply", "wait", "reverse")
            and first
            and not responded
            and len(away) == first + (2 if mode == "wait" else 0)
        ):
            cuts[str(target)] = int(bank.credit[target] + bank.debit[target])
            advance_reserved(bank, {target: answer}, limit=0)
            responded = True
        if len(home) == PERIODS:
            assert len(away) == PERIODS
            break
        assert not bank.settled
    words = since(bank, start)
    # Continue unused traffic all the way to a genuine settling.
    advance_reserved(bank, reverse=reverse)
    assert bank.settled
    return dict(words=words, grantsAtVersion=cuts), away


def run(seeds):
    result = {}
    for seed in seeds:
        historic = source_archive(seed)
        cold = Settlement(
            prepare(202, seed=seed, stock=4, reverse_priority=True)
        ).advance()
        for mask in range(16):
            source = settle(cold, grants(mask, PAIRS, "location"))
            assert (
                since(source, checkpoint(cold))
                == historic["modes"]["location"]["runs"][str(mask)]["words"]
            )
            for target in CLOCKS:
                modes = {}
                modes["quiet"], ref = trial(source, target, "quiet", [])
                for label in ("pass", "reply", "wait"):
                    modes[label], _ = trial(source, target, label, ref)
                if mask == 0:
                    ctrl, _ = trial(source, target, "reverse", ref, True)
                    assert ctrl == modes["reply"]
                result[f"{seed}/{mask}/{target}"] = modes
    return result


if __name__ == "__main__":
    ap = ArgumentParser(description=__doc__)
    ap.add_argument("--record", action="store_true")
    ap.add_argument("--held", action="store_true")
    args = ap.parse_args()
    if not __debug__:
        ap.error("Assertions required")
    output = HERE / ("held-books.json.gz" if args.held else "books.json.gz")
    raw = json.dumps(
        run((1502, 1503) if args.held else (1501,)),
        sort_keys=True,
        separators=(",", ":"),
    ).encode()
    if args.record:
        output.write_bytes(gzip.compress(raw, mtime=0))
    assert gzip.decompress(output.read_bytes()) == raw
    print(
        "Complete clock-funded calls, muted and waiting replies, including reversed work, replayed."
    )
