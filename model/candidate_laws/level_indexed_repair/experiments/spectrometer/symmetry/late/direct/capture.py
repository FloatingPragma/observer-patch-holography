"""Preserve uncut local books and the direct fields delivered by v0.1."""

from hashlib import sha256
import gzip
from itertools import product
import json
from pathlib import Path
from random import Random
from runpy import run_path
import sys


HERE = Path(__file__).resolve().parent
ARCHIVE = HERE / "direct.json.gz"
cap = run_path(str(HERE.parent / "capture.py"))
TRIALS = list(product(range(3), (False, True), (False, True)))


def message(level):
    rng = Random(109141 + level)
    return "".join(rng.choice("AB") for _ in range(96))


def sites(a):
    keep = {0, a.bea}
    assert a.sink not in a.near[[0, a.bea]]
    for u in (0, a.bea):
        keep.update(int(v) for v in a.near[u])
    assert len(keep) == 6
    for v in a.near[0]:
        if v != a.bea:
            assert set(a.near[v]).intersection(a.near[a.bea]) == {0}
    return sorted(keep)


def direct(bank, u, v):
    """Only fields on direct receipts, excluding controller annotations."""
    address = bank.a.address(v)
    dates = []
    first = None
    for event in bank.journal(u):
        if event["kind"] == "credit" and event["peer"] == address:
            door = event["peerFirstGateway"]
            if first is None:
                first = door
            assert first == door
            dates.append(event["latestForeignCredit"])
    assert dates
    return [first, dates]


def run(trial, reverse):
    level, priority, noise = trial
    prepare, settlement, reserve, advance = cap["library"]()
    a = prepare(level, seed=109051+level, reverse_priority=priority)
    panel = sites(a)
    cold = settlement(a).advance(reverse=reverse)
    assert cold.settled
    grants = []
    for x in message(level):
        if noise:
            grants.append(int(a.near[0, 0]))
        grants.append(0 if x == "A" else a.bea)
    bank = reserve(cold, grants * 3)
    truth = []
    for u in grants:
        v = a.bea if u == 0 else 0
        side = list(a.near[u]).index(v)
        ordinal = int(bank.sent[u, side])+1
        cut = int(bank.credit[u]+bank.debit[u])
        advance(bank, {u: 3}, reverse=reverse)
        assert bank.settled
        if u in (0, a.bea):
            triple = [int(x) & 7 for x in bank.words(u)[cut:cut+3]]
            assert sorted(triple) == [0, 1, 2]
            truth.append([u, ordinal, 1+triple.index(side)])
    fields = [direct(bank, 0, a.bea), direct(bank, a.bea, 0)]
    books = [bank.words(u).tobytes().hex() for u in panel]
    return [trial, books, fields, truth, bank.fingerprint()]


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Use assertions. Omit --record to verify.")
    rows = []
    for trial in TRIALS:
        row = run(trial, False)
        assert run(trial, True) == row
        rows.append(row)
    data = json.dumps(rows, separators=(",", ":")).encode()
    if "--record" in sys.argv:
        with ARCHIVE.open("xb") as f:
            f.write(gzip.compress(data, mtime=0))
    assert gzip.decompress(ARCHIVE.read_bytes()) == data
    print(sha256(data).hexdigest(), len(data), ARCHIVE.stat().st_size)
