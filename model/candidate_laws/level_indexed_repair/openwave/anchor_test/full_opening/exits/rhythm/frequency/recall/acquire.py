"""Reproduce the order-sensitive readout with the ordinary settlement kernel."""

from gzip import compress, decompress
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
Q = run_path(str(HERE.parent / "acquire.py"))
LAB, A = Q["LAB"], Q["A"]
PLAN = "268fd9152a689c6245eff4a9f85662c46f9147c24a04561c5058570b279f62e4"


def cases():
    for p in ("AB", "BA"):
        for n in (10, 48, 91, 160):
            for mode in ("first", "second", "fixed"):
                yield p, n, mode, 2
            if n > 10:
                for mode in ("first", "second"):
                    yield p, n, mode, 1
                yield p, n, "first", 0
    for p, n in product(("", "A", "B", "AB", "BA", "AA", "BB"), (240, 300)):
        yield p, n, "both", 0


def trial(base, flip, prep, budget, selector, gain, reverse):
    twin = selector == "both"
    total = budget if twin else 240
    ops = [34 if label == "A" else 37 for label in prep]
    balance = [] if twin else [26, 30] * 2 + list(range(32, 37)) * 6
    bank = LAB["reserve"](base, ops + [0, 1] * total + balance + [26])

    def advance(payment=(), limit=-1):
        LAB["advance_reserved"](bank, payment, limit=limit, reverse=reverse)

    def clear(payment):
        start = A["cut"](bank)
        advance(payment)
        assert bank.settled and all(bank.stock[:38] == 1)
        return A["since"](bank, start)

    prime = clear({0: 2, 1: 68})
    preparation = [clear([v]) for v in ops]
    initial = A["cut"](bank)
    gate, payer = None, None
    if not twin:
        # Use only 30's two local receipts, regardless of their discharge boundaries.
        slots = sorted([19, 29, 37], reverse=flip)
        incoming = [
            slots[b - 251]
            for page in preparation
            for b in bytes.fromhex(page.get("30", ""))
            if b >= 251
        ]
        a, b = incoming
        payer = {"first": a, "second": b, "fixed": 29}[selector]
        token = 251 + slots.index(payer)

    opening = {0: budget - 2, 1: budget - 68} if twin else {1: budget}
    last18, last30 = initial[18], initial[30]
    d, c = int(bank.debit[18]), int(bank.credit[11])
    reports = []
    advance(opening, 0)
    while not bank.settled:
        advance((), 1)
        pos = int(bank.debit[18] + bank.credit[18])
        if (253 if flip else 251) in bank.words(18)[last18:pos]:
            reports.append([int(bank.debit[18]) - d, int(bank.known[18, 1]) - c])
        last18 = pos
        if not twin and gain and gate is None:
            end = int(bank.debit[30] + bank.credit[30])
            if token in bank.words(30)[last30:end]:
                gate = end - initial[30]
                advance({30: gain}, 0)
            last30 = end
    assert bank.settled and all(bank.stock[:38] == 1)
    release = A["since"](bank, initial)
    restore = {}
    if not twin:
        rest = [0] * 238 + [1] * (172 - budget) + [26] * 2 + [30] * (2 - gain)
        restore = clear(rest + list(range(32, 37)) * 6)
    probe = clear([26])
    assert not bank.remaining
    return dict(
        prep=prep,
        budget=budget,
        selector=selector,
        gain=gain,
        prime=prime,
        preparation=preparation,
        payer=payer,
        gate=gate,
        release=release,
        reports=reports,
        restore=restore,
        probe=probe,
    )


def acquire():
    assert sha256((HERE / "PLAN.md").read_bytes()).hexdigest() == PLAN
    result = []
    for flip in (False, True):
        base = LAB["Settlement"](
            LAB["prepare"](0, placement=1, seed=1744, stock=4, reverse_priority=flip)
        ).advance()
        runs = []
        for spec in cases():
            row = trial(base, flip, *spec, False)
            assert row == trial(base, flip, *spec, True)
            runs.append(row)
        result.append(dict(flip=flip, cold=A["since"](base, [0] * 38), runs=runs))
        print(len(runs), "releases, reversed priority", flip, flush=True)
    return json.dumps(result, sort_keys=True, separators=(",", ":")).encode()


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Run python3 -IB acquire.py [--record]")
    raw = acquire()
    path = HERE / "books.json.gz"
    print(sha256(raw).hexdigest(), len(raw))
    if sys.argv[1:]:
        with path.open("xb") as stream:
            stream.write(compress(raw, mtime=0))
    assert decompress(path.read_bytes()) == raw
