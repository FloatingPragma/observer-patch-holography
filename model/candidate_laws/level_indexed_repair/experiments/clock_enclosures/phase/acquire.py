"""Replay three and four first-dispatch clocks on complete Level 3 openings."""

from dataclasses import replace
import gzip
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
from runpy import run_path
import sys


HERE = Path(__file__).resolve().parent
BASE = HERE.parents[1] / "source_cone_geometry/arrivals/reciprocity/replies/pulses/echoes"
HISTORY = run_path(str(BASE / "hidden_histories/compare.py"))
Settlement = HISTORY["BRANCH"]["A"]["Settlement"]
PAYERS = (522, 530, 532, 542)
READERS = (535, 539, 541)


def prepare(probe, priority, variant, recipient, second=None):
    a = HISTORY["opening"](probe, priority, variant)
    hand, stock = a.hand.copy(), a.stock.copy()
    stock[0] -= 1
    stock[532] += 1
    assert stock[0] >= 1 and stock[532] == 2 and stock.sum() == 51000
    hand[532] = list(a.near[532]).index(recipient)
    if second is not None:
        stock[522] -= 2999
        stock[0] += 2999
        assert stock[522] == 2 and stock.sum() == 51000
        hand[522] = list(a.near[522]).index(second)
    return replace(a, hand=hand, stock=stock)


def prefix(bank, who):
    """Stop at a reader's first issue. Keep a payer's initial issues only."""
    entries = iter(bank.journal(who))
    assert next(entries)["kind"] == "opening"
    result = []
    for entry in entries:
        if who in PAYERS and entry["kind"] == "credit":
            break
        result.append(entry)
        if who not in PAYERS and entry["kind"] == "debit":
            break
    return result


def settled(a, reverse, readers):
    bank = Settlement(a).advance(reverse=reverse)
    assert bank.settled
    return {
        "fingerprint": bank.fingerprint(),
        "addresses": {u: a.address(u) for u in PAYERS + readers + (516,)},
        "entries": {u: prefix(bank, u) for u in PAYERS + readers},
    }


def acquire(reverse, extra):
    axes = [(False, True), (False, True), (0, 1), (535, 539)]
    if extra:
        axes.append((527, 539))
    for settings in product(*axes):
        row = settled(prepare(*settings), reverse, READERS + (527,) if extra else READERS)
        yield {"opening": settings, **row}


def replay(reverse, extra):
    data = json.dumps(list(acquire(reverse, extra)), separators=(",", ":")).encode()
    file = HERE / ("four.json.gz" if extra else "dispatch.json.gz")
    if not file.exists() and not reverse:
        with file.open("xb") as target:
            target.write(gzip.compress(data, mtime=0))
    assert gzip.decompress(file.read_bytes()) == data
    print(file.name, sha256(data).hexdigest(), flush=True)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--reverse-work"]):
        sys.exit("Enable assertions. Optional argument --reverse-work.")
    for four in (False, True):
        replay(bool(sys.argv[1:]), four)
