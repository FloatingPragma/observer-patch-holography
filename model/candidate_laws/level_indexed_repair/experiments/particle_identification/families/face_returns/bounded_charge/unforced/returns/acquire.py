"""Price each directed job around ordinary returns against the original quiet standard."""

from copy import deepcopy
from dataclasses import replace
from pathlib import Path
from runpy import run_path
import gzip
import json
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
A = run_path(str(HERE.parent / "acquire.py"))
READER = run_path(str(HERE.parent / "read.py"))
CORE, WORK = A["CORE"], A["WORK"]
CASES = (
    (1477, 651, (22, 24, 30)),
    (1480, 3048, (247, 249, 251)),
    (1481, 1500, (76, 78, 80)),
)


def panel(bank, u):
    bids = []
    for bid in range(4):
        child = deepcopy(bank)
        CORE.advance_reserved(child, [u] * bid, limit=0)
        tickets = []
        while (ticket := WORK["pay"](child, u)) is not None:
            tickets.append(ticket)
        bids.append(tickets)
    return bids


def take(seed, u, returns, entry):
    op = WORK["prepare"](202, seed=seed)
    names = {2 * j + i: str(2 * h + i) for j, h in enumerate(op.names) for i in (0, 1)}
    ids = {v: k for k, v in names.items()}
    bank = CORE.reserve(WORK["Settlement"](op), [u] * 4)
    tail = entry["lastWalk"]
    if "firstCut" in entry:
        bank.advance(limit=entry["firstCut"])
    else:
        goal = int(op.stock.sum() - op.active.sum())
        exits = int(np.count_nonzero((op.near == op.sink) & op.active[:, None]))
        while goal - int(bank.stock[-1]) > 1:
            bank.advance(limit=max(1, (goal - int(bank.stock[-1]) - 2) // exits))
        assert goal - int(bank.stock[-1]) == 1
    quiet_op = replace(
        op, stock=op.active.astype(op.stock.dtype), hand=bank.hand.copy()
    )
    quiet = CORE.reserve(WORK["Settlement"](quiet_op).advance(), [u] * 4)
    record = dict(quiet=panel(quiet, u), station=names[u], returns=returns, cuts={})
    gates = {j + offset for j in returns for offset in (-1, 0, 1)}
    for j, ticket in enumerate(tail):
        payer = ids[ticket[0]]
        assert np.flatnonzero(bank.stock[:-1] > 1).tolist() == [payer]
        if j in gates:
            record["cuts"][j] = panel(bank, u)
        if j == max(gates):
            break
        before = int(bank.debit[payer])
        while bank.debit[payer] == before:
            bank.advance(limit=1)
        v = ids[ticket[1]]
        assert [
            names[payer],
            names[v],
            int(bank.words(payer)[-1]),
            int(bank.words(v)[-1]),
            int(bank.debit[payer]),
            int(bank.credit[v]),
        ] == ticket
    return record


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions; --record creates missing books.")
    entries = READER["load"](READER["UN"] / "seeds202.json.gz")
    entries["1477"] = READER["load"](
        READER["PI"] / "joint/pair_line/return_scan/natural/books.json.gz"
    )["202"]
    out = {s: take(s, u, gates, entries[str(s)]) for s, u, gates in CASES}
    raw = json.dumps(out, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if sys.argv[1:] and not path.exists():
        with path.open("xb") as stream:
            stream.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print(
        "Three clocked return series matched. Every directional job through refusal was reacquired."
    )
