"""Apply planned grants at each fresh cut, then allow all tasks to run freely."""

import gzip
import json
import sys
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
plan = run_path(str(HERE / "completion.py"))["plan"]
reader = run_path(str(HERE / "read.py"))
P = run_path(str(HERE / "probe.py"))
A = P["ACQ"]
reserve, advance, tapes, date, ids = (
    A[k] for k in ("reserve", "advance", "tapes", "date", "IDS")
)


def acquire():
    cold = A["R"]["LAB"]["native_open"](5007, False)
    roster, start, _ = reader["measured_chart"](
        reader["load"](reader["PRIOR"] / "receipts.json.gz")["19"]
    )

    def complete(bank):
        ready, stock, ticks = reader["price"](A["panel"](bank), roster)
        assert all(ticks[u] == bank.credit[u] for u in ids)
        grants, _ = plan(roster, start, ready, stock)
        after = reserve(bank, grants)
        advance(after, grants)
        assert after.settled
        assert all(after.hand[u] == start[u] and after.stock[u] == 1 for u in ids)
        return grants, tapes(after, ids, date(bank))

    flights = []
    for u in (0, 1):
        bank = reserve(cold, [u])
        advance(bank, [u], limit=0)
        cuts = [complete(bank)]
        while not bank.settled:
            before = bank.debit.sum()
            bank.advance(limit=1)
            if bank.debit.sum() != before:
                cuts.append(complete(bank))
        flights.append(cuts)
    turns = [
        complete(P["install"](cold, u, v, paid)[0])
        for u, v in P["PAIRS"]
        for paid in (False, True)
    ]
    return dict(flights=flights, turns=turns)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. Use --record only for a new archive.")
    raw = json.dumps(acquire(), sort_keys=True, separators=(",", ":")).encode()
    target = HERE / "completed.json.gz"
    if sys.argv[1:] and not target.exists():
        with target.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(target.read_bytes()) == raw
    print("All 103 stopped flight cuts and twelve individual preparations restored.")
