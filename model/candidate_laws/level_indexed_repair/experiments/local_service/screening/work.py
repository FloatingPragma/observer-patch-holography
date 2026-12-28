"""Ask each stopped gate to do work through one specified door before any returns."""

import argparse
import ctypes
import gzip
import json
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from acquire import (
    FIELDS,
    Settlement,
    View,
    advance_reserved,
    drain,
    native,
    prepare,
    reserve,
)
from read import calibrate, predict


def prices(seed):
    data = json.loads(gzip.decompress((HERE / f"books-{seed}.json.gz").read_bytes()))
    reference = json.loads(gzip.decompress((HERE / "books-1879.json.gz").read_bytes()))
    responses, _ = calibrate(reference)
    cold = Settlement(prepare(0, placement=1, seed=seed, stock=4)).advance()
    observed = {}
    for source in range(2, 38):
        for dose in (0, 193):
            if dose == 0 and source != 2:
                continue
            bank = reserve(cold, {source: dose})
            advance_reserved(bank, {source: dose}, limit=0)
            drain(bank, source, {0, 1})
            credit_at_hold = bank.credit.copy()
            before = bank.credit + bank.debit
            # Each gate requests permission to pay until its available work is
            # exhausted. Their neighbours receive and defer their own payments.
            # The independent measurement uses the issued and received words.
            script = np.array(
                [p for p in (0, 1) for _ in range(int(bank.stock[p]) - 1)],
                dtype=np.int32,
            )
            view = View(*(getattr(bank, key).ctypes.data for key in FIELDS))
            err = native().mounted(
                ctypes.byref(view),
                bank.a.sink,
                bank.a.bea,
                bank.front.shape[1],
                script.ctypes.data,
                len(script),
            )
            assert not err and bank.stock[0] == bank.stock[1] == 1
            end = bank.credit + bank.debit
            book = {}
            results = {}
            for p, task in ((0, 3), (1, 2)):
                words = bank.words(p)[before[p] : end[p]]
                assert all(w % 8 < 3 for w in words)
                task_book = bank.words(task)[before[task] : end[task]]
                slot = list(bank.near[p]).index(task)
                receipt = 3 + list(bank.priority[task]).index(p)
                payments = [int(w >> 3) for w in words if w % 8 == slot]
                confirmations = [int(w >> 3) for w in task_book if w % 8 == receipt]
                assert payments == confirmations
                book[str(p)] = words.tobytes().hex()
                book[str(task)] = task_book.tobytes().hex()
                count = len(words)
                lo, hi = predict(responses[(0, 1), p], source, dose)
                # Include any opening side: each specified door occurs once
                # in every three issues. Round outward for the partial turn.
                interval = [lo // 3, (hi + 2) // 3]
                assert interval[0] <= len(payments) <= interval[1]
                assert int(credit_at_hold[p] - cold.credit[p]) == count
                results[str(p)] = dict(
                    target=task,
                    allPaid=count,
                    paidOnNamedDoor=len(payments),
                    withoutReadingCapture=interval,
                    issuedOnCredit=int(credit_at_hold[p]),
                )
            for station in (10, 11):
                book[str(station)] = (
                    bank.words(station)[before[station] : end[station]].tobytes().hex()
                )
            observed[f"{dose}/{source}"] = dict(
                results=results,
                books=book,
                beforeWorkCredit={str(i): int(credit_at_hold[i]) for i in (10, 11)},
            )
            bank.advance()
    return observed


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--record", action="store_true")
    args = cli.parse_args()
    results = {str(seed): prices(seed) for seed in (1879, 1901)}
    raw = json.dumps(results, separators=(",", ":"), sort_keys=True).encode()
    path = HERE / "work-books.json.gz"
    if args.record:
        path.write_bytes(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print(
        "Verified 144 held positive-dose work tests on specified doors, plus the two blank copies."
    )
