"""Acquire cycles, freely moving grants and priced closing cuts on a whole sphere."""

from pathlib import Path
from runpy import run_path
from collections import Counter
import json
import gzip
import sys

HERE = Path(__file__).resolve().parent
R = run_path(str(HERE.parent / "event_balance/portable_charge/acquire.py"))
reserve, advance, mounted, tapes = (
    R[k] for k in ("reserve", "advance", "mounted", "tapes")
)
IDS = range(38)
TRIALS = (
    (0, 1),
    (0, 0),
    (1, 1),
    (12, 15),
    (20, 0),
    (0, 3, 8, 17, 28),
    (32, 35, 37),
    (7,) * 7,
)


def date(bank):
    return bank.debit + bank.credit


def panel(bank):
    out = []
    for u in IDS:
        fork = reserve(bank, [u])
        cut = date(fork)
        free = mounted(fork, u)
        assert free in (0, 8)
        assert mounted(fork, u) == 8
        new = advance(fork, [u], limit=0)
        assert mounted(new, u) == 0
        assert mounted(new, u) == 8
        out.append(
            [int(bank.credit[u]), {i: x for i, x in tapes(new, IDS, cut).items() if x}]
        )
    return out


def batch(cold, grants, reverse=False):
    bank = reserve(cold, grants)
    advance(bank, grants, reverse=reverse)
    assert bank.settled
    return tapes(bank, IDS, date(cold)), bank


def flight(cold, u, reverse):
    bank = reserve(cold, [u])
    advance(bank, [u], limit=0, reverse=reverse)
    cuts = [panel(bank)]
    while not bank.settled:
        before = int(bank.debit.sum())
        bank.advance(limit=1, reverse=reverse)
        if int(bank.debit.sum()) != before:
            assert int(bank.debit.sum()) == before + 1
            cuts.append(panel(bank))
    return {"words": tapes(bank, IDS, date(cold)), "cuts": cuts}


def acquire():
    cold = R["LAB"]["native_open"](5007, False)
    assert cold.a.fallback_collector == 19
    opening = R["LAB"]["read"]("calibration.json.gz")
    earlier = next(
        row for row in opening["openings"] if row["seed"] == 5007 and not row["reverse"]
    )
    assert earlier["books"] == [cold.words(i).tobytes().hex() for i in IDS]
    cycles = []
    for u in IDS:
        words, bank = batch(cold, {u: 6480})
        assert all(bank.hand[v] == cold.hand[v] and bank.stock[v] == 1 for v in IDS)
        cycles.append(words)
    mixtures = []
    for seq in TRIALS:
        words, bank = batch(cold, Counter(seq))
        mixtures.append([seq, words, panel(bank)])
    flights = []
    for u in (0, 1):
        row = flight(cold, u, False)
        assert row == flight(cold, u, True)
        flights.append(row)
    return dict(cycles=cycles, mixtures=mixtures, flights=flights)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. Use --record only for a new archive.")
    data = acquire()
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    target = HERE / "receipts.json.gz"
    if sys.argv[1:] and not target.exists():
        with target.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(target.read_bytes()) == raw
    print(
        "38 complete source cycles, 8 mixed preparations and both priced flights verified."
    )
