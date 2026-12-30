"""Continue the existing weak experiment, preserving its complete original record."""

from dataclasses import replace
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
F = run_path(str(HERE / "forecast.py"))
ORIGINAL = run_path(str(HERE.parent / "acquire.py"))
A, shot, LAB = ORIGINAL["A"], ORIGINAL["SHOT"], ORIGINAL["LAB"]


def weak(opened, record, reverse):
    cut = opened.credit + opened.debit
    bank = A["reserve"](opened, {9: 1, 18: 1})
    A["advance_reserved"](bank, [9], limit=0)
    while bank.credit[18] == opened.credit[18]:
        assert not bank.settled
        bank.advance(limit=1, reverse=reverse)
    assert bank.words(18)[cut[18]:].tolist() == [4]
    A["advance_reserved"](bank, [18], limit=0)
    bank.advance(reverse=reverse)
    assert bank.settled and not bank.remaining
    assert LAB["PAY"]["words"](bank, cut) == record["books"]
    for home in (9, 18):
        delta = 0 if home == 9 else 1
        assert bank.funding_log[home, int(cut[home])+delta][-1] == 1
        assert record["grants"][str(home)] == [[delta, 1]]
    return bank


def acquire():
    assert (HERE / "forecast.json").is_file()
    previous, _, _, _ = F["calibration"]()
    mesh = A["prepare"](202, seed=1477)
    residents = np.zeros_like(mesh.stock)
    residents[list(A["layers"](mesh))] = 1
    blank = A["Settlement"](replace(mesh, stock=residents, mask=np.zeros_like(mesh.mask))).advance()
    books, extra = {}, {}
    for q in F["BUDGETS"]:
        panel = previous["panels"][str(q)]
        for reverse in (False, True):
            opened, source = shot(blank, 5, q, reverse=reverse)
            assert source == panel["source"]
            continued = weak(opened, panel['trials'][F["WEAK"]], reverse)
            for topped in ((False,True) if q == 97 else (False,)):
                bank = continued
                added = None
                if topped:
                    bank, added = shot(continued, 317, 1, reverse=reverse)
                prices = {}
                for home in (5,317,376):
                    _, one = shot(bank, home, 1, first=True, reverse=reverse)
                    two = None if one else shot(bank, home, 2, first=True, reverse=reverse)[1]
                    prices[str(home)] = [one,two]
                flights = {str(u):shot(bank, u, 1, reverse=reverse)[1] for u in (0,18)}
                key = str(q)+("+317" if topped else "")
                report = dict(deposit=added, bids=prices, flights=flights)
                if reverse:
                    assert books[key] == report
                else:
                    books[key] = report
                for tape in [*flights.values(), *(p for pair in prices.values() for p in pair if p)]:
                    for name in tape:
                        u = int(name)
                        extra[name] = [mesh.near[u].tolist(), mesh.priority[u].tolist()]
    return dict(books=books, roster=extra)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. Use --record only to create the archive.")
    raw = json.dumps(acquire(),separators=(",",":"),sort_keys=True).encode()
    path = HERE / "books.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as handle: handle.write(gzip.compress(raw,mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print("Verified 10 continued ordinary flights and release-price bids at three homes, both service orders.")
