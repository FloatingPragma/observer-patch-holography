"""Catch the original sender's last working transfer and buy its first working return."""

import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
P = run_path(str(HERE.parent / "acquire.py"))
CORE, WORK, RECORD = (P[k] for k in ("CORE", "WORK", "RECORD"))
SOURCE, TARGET = 6010, 6259


def acquire():
    entry = RECORD["load"](RECORD["UN"] / "seeds202.json.gz")["1480"]
    op = WORK["prepare"](202, seed=1480)
    ids = {str(2 * h + l): 2 * i + l for i, h in enumerate(op.names) for l in (0, 1)}
    ids[None] = op.sink

    def ticket(t):
        return [ids[t[0]], ids[t[1]], *t[2:]]

    bank = WORK["Settlement"](op)
    bank.advance(limit=entry["firstCut"])
    trail = list(map(ticket, entry["lastWalk"]))
    assert len(trail) == 1241
    for u, v, out, inc, debit, credit in trail[:-2]:
        while bank.debit[u] < debit:
            bank.advance(limit=1)
        assert [int(bank.words(u)[-1]), int(bank.words(v)[-1]), int(bank.debit[u]),
                int(bank.credit[v])] == [out, inc, debit, credit]
    assert trail[-2][:2] == [SOURCE, TARGET]
    assert np.flatnonzero(bank.stock[:-1] > 1).tolist() == [SOURCE]
    rows = {}
    for kept in (False, True):
        fork = CORE.reserve(bank, {SOURCE: 1, TARGET: 4})
        assert fork.stock[TARGET] == 1
        fork.stock[TARGET] -= 1
        fork.stock[-1] += 1
        if not kept:
            fork.stock[SOURCE] -= 1
            fork.stock[-1] += 1
        CORE.advance_reserved(fork)
        assert fork.settled and not np.any(fork.stock[:-1] > 1)
        assert fork.stock[TARGET] == int(kept)
        catch = None
        if kept:
            catch = [SOURCE, TARGET, int(fork.words(SOURCE)[-1]), int(fork.words(TARGET)[-1]),
                     int(fork.debit[SOURCE]), int(fork.credit[TARGET])]
            assert catch == trail[-2]
        else:
            assert np.array_equal(fork.credit, bank.credit)
        tests = {}
        for n in range(5):
            copy = CORE.reserve(fork, {})
            CORE.advance_reserved(copy, {TARGET: n}, limit=0)
            payments = []
            while (paid := WORK["pay"](copy, TARGET)) is not None:
                row = ticket(paid)
                payments.append(row)
                if row[1] == SOURCE:
                    break
            tests[n] = payments
        rows[int(kept)] = dict(catch=catch, tests=tests)
    return dict(level=202, seed=1480, incoming=trail[-3:], arms=rows)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. Use --record to create a missing book.")
    path = HERE / "books.json"
    result = json.dumps(acquire(), indent=2) + "\n"
    if sys.argv[1:] and not path.exists():
        with path.open("x") as f:
            f.write(result)
    assert path.read_text() == result
    print("Caught the original penultimate payment and reproduced all ten price trials.")
