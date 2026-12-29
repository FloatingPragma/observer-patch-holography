"""Unforced pulse trains and single-pulse interrupted captures on their native cuts."""

from copy import deepcopy
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys
import numpy as np

HERE = Path(__file__).resolve().parent
PRIOR = run_path(str(HERE.parent / "acquire.py"))
BASE, CONT = (PRIOR["GATE"][k] for k in ("BASE", "CONT"))
R, INLETS = 3432, (3249, 3251)


def capture_targets(pages):
    target = {1380}  # Same final receipt as the original eighteen-contact path.
    for u in INLETS:
        page = pages[u]
        ticks = 0
        dates = []
        for word in bytes.fromhex(page["words"]):
            k = word % 8
            if k >= 3:
                ticks += page["priority"][k-3] != R
            elif page["doors"][k] == R:
                dates.append(ticks)
        arrivals = []
        credit = 0
        for word in bytes.fromhex(pages[R]["words"]):
            k = word % 8
            if k >= 3:
                credit += 1
                if pages[R]["priority"][k-3] == u:
                    arrivals.append(credit)
        assert len(arrivals) == len(dates)
        for period in (2,3):
            first = next(i for i in range(len(dates)-2)
                         if dates[i+2]-dates[i+1] == dates[i+1]-dates[i] == period)
            target.update(arrivals[first:first+3])
    return target


def bill(parent):
    child = deepcopy(parent)
    paid = []
    while (ticket := BASE["pay"](child, R)) is not None:
        paid.append(ticket)
    assert child.stock[R] == 1
    return dict(tickets=paid, rejected=True, closingStock=int(child.stock[R]))


def price(bank, payers, target, pages):
    # The donors are on the same lane. Replaying the senders in the
    # receiver's true priority reproduces its full book through the chosen
    # credit, while buying no task at the receiver before the two assays.
    child = deepcopy(bank)
    prefix = []
    for u in payers:
        while child.near[u,child.hand[u]] != R:
            prefix.append(BASE["pay"](child,u))
            assert prefix[-1] is not None
        if child.credit[R] + 1 != target:
            prefix.append(BASE["pay"](child,u))
            continue
        closed = bill(child)
        before = int(child.credit[R] + child.debit[R])
        assert child.words(R).tobytes() == bytes.fromhex(pages[R]["words"])[:before]
        receipt = BASE["pay"](child,u)
        assert receipt[5] == target
        assert child.words(R).tobytes() == bytes.fromhex(pages[R]["words"])[:before+1]
        return dict(inlet=u, prefix=prefix, missed=closed, paid=receipt, captured=bill(child),
                    sourceCredit=int(child.credit[u]), receiverDebit=int(bank.debit[R]))
    raise AssertionError("Target absent from the actual intake.")


def capture():
    opening = BASE["prepare"](202, seed=1480)
    settled = BASE["Settlement"](opening).advance()
    sites = {R, *INLETS}
    for u in (*INLETS, R):
        sites.update(map(int, opening.near[u]))
    pages = {u: dict(address=BASE["name"](opening,u), doors=opening.near[u].tolist(),
                     priority=opening.priority[u].tolist(), hand=int(opening.hand[u]),
                     words=settled.words(u).tobytes().hex()) for u in sorted(sites)}
    target = capture_targets(pages)
    # Unused capacity permits the interrupted work assays. No unit is granted.
    bank = CONT["reserve"](BASE["Settlement"](opening), {u: 32 for u in {R, *opening.near[R]}})
    records = {}
    while target:
        assert not bank.settled
        lane = int(bank.progress[0]) % 2
        if lane != R % 2:
            payers = []
            for entry in bank.priority[R]:
                u = int(entry)
                budget = min(3, int(bank.stock[u])-1)
                if any(bank.near[u,(int(bank.hand[u])+i)%3] == R for i in range(budget)):
                    payers.append(u)
            first = int(bank.credit[R]) + 1
            for wanted in sorted(target.intersection(range(first, first+len(payers)))):
                records[wanted] = price(bank,payers,wanted,pages)
                target.remove(wanted)
        bank.advance(limit=1)
    return dict(level=202, placement=1, seed=1480, stock=4, pages=pages, prices=records)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    raw = json.dumps(capture(), sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if sys.argv[1:] and not path.exists():
        with path.open("xb") as stream:
            stream.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
