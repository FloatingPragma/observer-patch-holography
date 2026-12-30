"""Intervene at two positive native receipts and record paid prices on held copies."""

import argparse
import ctypes
import gzip
import json
from pathlib import Path
from runpy import run_path

import numpy as np

HERE = Path(__file__).resolve().parent
OLD = run_path(str(HERE.parent / "acquire.py"))
physical = OLD["physical"]
prices = OLD["base"]["common"]["prices"]
from engine import FIELDS, View, native  # noqa: E402

Y, O, IN = OLD["Y"], OLD["OUT"], 32674310
P, M = 32674332, 32676864
SOURCES = tuple(path[0] for path in OLD["ARMS"])
SITES = (Y, O, IN, P, M)
DOSES = (0, 1, 6, 12, 24, 48)
MODES = ("retained", "withdrawn", "local-refill", "early-divert", "late-divert",
         "double-divert", "gap", "gap-refill", "held", "held-relay", "held-relay-empty")


def park(bank, i):
    assert bank.stock[i] >= 2
    bank.stock[i] -= 1
    bank.stock[bank.a.sink] += 1


def mounted_issue(bank, i):
    view = View(*(getattr(bank, k).ctypes.data for k in FIELDS))
    job = ctypes.c_int32(i)
    assert native().mounted(ctypes.byref(view), bank.a.sink, bank.a.bea,
                            bank.front.shape[1], ctypes.byref(job), 1) == 0


def books(bank, cut, names):
    return {str(names[int(i)]): bank.words(i)[int(cut[i]):].tobytes().hex()
            for i in np.flatnonzero(bank.credit + bank.debit != cut)}


def run(width):
    cases = {}
    rosters = [{}, {}]
    for reverse, roster in enumerate(rosters):
        for gap in (False, True):
            cold, ids, _ = OLD["apparatus"](width, reverse, IN if gap else None)
            names = {i: u for u, i in ids.items()}
            for donor in SOURCES:
                for mode in MODES:
                    if mode.startswith("gap") != gap:
                        continue
                    # A spare, unadmitted reservation keeps the budget check active while
                    # the intervention parks stock at the terminal collector.
                    source = physical.reserve(cold, [ids[donor], ids[Y]])
                    physical.advance_reserved(source, [ids[donor]], limit=0)
                    if mode.startswith("held"):
                        park(source, ids[donor])
                        source.advance()
                    else:
                        stop = IN if gap else Y
                        while not source.credit[ids[stop]]:
                            assert not source.settled
                            source.advance(limit=1)
                    start = source.credit + source.debit
                    source_book = books(source, np.zeros_like(start), names)
                    if mode in ("withdrawn", "local-refill", "early-divert", "double-divert"):
                        park(source, ids[Y])
                    if mode in ("local-refill", "gap-refill"):
                        source = physical.reserve(source, [ids[Y]])
                        physical.advance_reserved(source, [ids[Y]], limit=0)
                    if mode in ("early-divert", "late-divert", "double-divert", "held-relay", "held-relay-empty"):
                        source = physical.reserve(source, [ids[O]] * 2)
                        assert source.stock[ids[O]] == 0 and source.debit[ids[Y]] == 0
                        physical.advance_reserved(source, [ids[O]] * 2, limit=0)
                        mounted_issue(source, ids[O])
                        assert source.credit[ids[Y]] == (1 if mode.startswith("held") else 2)
                        assert source.stock[ids[O]] == 1
                        if mode in ("late-divert", "double-divert", "held-relay-empty"):
                            park(source, ids[Y])
                    surgery = books(source, start, names)
                    first = prices(source, ids, SITES, roster, through_cost=True)
                    trials = {}
                    for dose in DOSES:
                        bank = physical.reserve(source, {ids[Y]: dose})
                        cut = bank.credit + bank.debit
                        physical.advance_reserved(bank, [ids[Y]] * dose)
                        assert bank.settled
                        trials[dose] = {
                            "books": books(bank, cut, names),
                            "prices": prices(bank, ids, SITES, roster, through_cost=True),
                        }
                    cases[f"{reverse}/{donor}/{mode}"] = {
                        "arrival": source_book, "intervention": surgery,
                        "prices": first, "trials": trials,
                    }
    return {"rosters": rosters, "cases": cases}


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    rows = run(4)
    assert rows == run(7)
    raw = json.dumps(rows, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if args.record:
        with path.open("xb") as out:
            out.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print("396 continuations, including custody and fresh deliveries, match on both collars.")
