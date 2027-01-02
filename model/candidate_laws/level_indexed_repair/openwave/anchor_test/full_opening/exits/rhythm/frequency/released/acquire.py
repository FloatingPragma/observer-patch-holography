"""Capture a two-site launch with no further funding before clearance."""

from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
Q = run_path(str(HERE.parent / "acquire.py"))
LAB, A = Q["LAB"], Q["A"]
PLAN = "dd98f68c2fde0722e7e64b9b432d9d2cecc277b17ce07a93f922ef9a1ddbbd1d"


def trial(base, flip, prep, zero, one, early, reverse):
    bank = LAB["reserve"](base, list(prep) + [0] * zero + [1] * one + [26])

    def advance(payment=(), limit=-1):
        LAB["advance_reserved"](bank, payment, limit=limit, reverse=reverse)

    def clear(payment):
        before = A["cut"](bank)
        advance(payment)
        assert bank.settled and all(bank.stock[:38] == 1)
        return A["since"](bank, before)

    prime = {0: 4, 1: 17}
    setup = [clear(prime)] if early else []
    setup.extend(clear([u]) for u in prep)
    if not early:
        setup.append(clear(prime))
    lane = int(bank.progress[0] % 2)
    initial = A["cut"](bank)
    last = initial[18]
    d, c = int(bank.debit[18]), int(bank.credit[11])
    reports = []
    advance({0: zero - 4, 1: one - 17}, 0)
    while not bank.settled:
        advance((), 1)
        pos = int(bank.debit[18] + bank.credit[18])
        if (253 if flip else 251) in bank.words(18)[last:pos]:
            reports.append([int(bank.debit[18]) - d, int(bank.known[18, 1]) - c])
        last = pos
    assert all(bank.stock[:38] == 1)
    pages = A["since"](bank, initial)
    probe = clear([26])
    assert not bank.remaining
    return [setup, lane, pages, reports, probe]


def acquire():
    assert sha256((HERE / "PLAN.md").read_bytes()).hexdigest() == PLAN
    cases = run_path(str(HERE / "read.py"))["cases"]
    records = []
    for flip in (False, True):
        base = LAB["Settlement"](
            LAB["prepare"](0, placement=1, seed=1744, stock=4, reverse_priority=flip)
        ).advance()
        panel = []
        for job in cases():
            result = trial(base, flip, *job, False)
            assert result == trial(base, flip, *job, True)
            panel.append([job, result])
        records.append([flip, A["since"](base, [0] * 38), panel])
        print("Priority", flip, len(panel), "both traversals", flush=True)
    return json.dumps(records, sort_keys=True, separators=(",", ":")).encode()


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates an absent archive.")
    raw = acquire()
    path = HERE / "books.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as stream:
            stream.write(compress(raw, mtime=0))
    assert raw == decompress(path.read_bytes())
    print(sha256(raw).hexdigest(), len(raw))
