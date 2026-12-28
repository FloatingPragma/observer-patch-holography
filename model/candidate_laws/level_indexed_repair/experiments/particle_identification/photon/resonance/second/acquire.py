"""Acquire second-payment controls, physical three-door work and radial reports."""

import copy
import ctypes
import gzip
import json
from pathlib import Path
import runpy
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
LAB = runpy.run_path(str(HERE.parent / "acquire.py"))
D, DRIVE, PILOT = (LAB[k] for k in ("D", "DRIVE", "PILOT"))
reserve, admit, permit = (LAB[k] for k in ("reserve", "advance_reserved", "permit"))
words = LAB["BENCH"]["words"]
CLOSERS = (162, 320, 1606)
CUTS = (5, 6, 99, 101, 399, 400)  # hundredths of isolated-impulse power


def difference(first, last):
    assert all(last.get(k, "").startswith(v) for k, v in first.items())
    return {
        k: v[len(first.get(k, "")) :] for k, v in last.items() if first.get(k, "") != v
    }


def offer(bank, payer):
    """A withdrawn permission for an unfunded station writes no physical word."""
    action = np.asarray([payer], dtype=np.int32)
    view = LAB["View"](*(getattr(bank, f).ctypes.data for f in LAB["FIELDS"]))
    status = LAB["native"]().mounted(
        ctypes.byref(view),
        bank.a.sink,
        bank.a.bea,
        bank.front.shape[1],
        action.ctypes.data,
        1,
    )
    assert status in (0, 8)


def work(bank, loc):
    trial = copy.deepcopy(bank)
    prior = words(trial)
    for _ in range(16):
        offer(trial, loc(D))
    issued = words(trial)
    # Independently close all three receiving books; no other station has permission.
    admit(trial, {loc(u): 4 for u in CLOSERS}, limit=0)
    for u in CLOSERS:
        permit(trial, [loc(u)] * 3)
    closed = words(trial)
    # Calibrate exhaustion with two fresh units at 160.
    admit(trial, {loc(D): 2}, limit=0)
    for _ in range(3):
        offer(trial, loc(D))
    return {
        "payout": difference(prior, issued),
        "closing": difference(issued, closed),
        "refill": difference(closed, words(trial)),
    }


def save_cut(bank, loc, step):
    z, _ = LAB["reading"](bank, loc(D), loc(DRIVE), step)
    return {
        "science": words(bank),
        "work": work(bank, loc),
        "power": {
            str(c): LAB["report"](bank, loc, abs(z) ** 2 > c / 100) for c in CUTS
        },
    }


def collect(radius, step):
    cases, sites = {}, set()
    for source in ("blank", "flight"):
        initial, loc = LAB["prepare"](radius, source)
        # Both final payers are funded identically regardless of the selected burst.
        # Work close, refill, direct deposit and threshold reporters have separately
        # reserved budgets, admitted only in the particular fork using them.
        funds = {loc(DRIVE): 3, loc(PILOT): 39}
        reserved = {**funds, loc(D): 7, **{loc(u): 4 for u in CLOSERS}}
        start = reserve(initial, reserved)
        admit(start, funds, limit=0)
        cases[source] = save_cut(start, loc, step)
        if source == "blank":
            continue
        for gap in (6, 13):
            common = copy.deepcopy(start)
            permit(common, [loc(PILOT)] * (3 * (gap - 1)))
            for payer in (DRIVE, PILOT):
                # The next two services go to the payer's other neighbours. Its
                # third is the specified issue to 160, in both actual settings.
                before = copy.deepcopy(common)
                permit(before, [loc(payer)] * 2)
                assert int(before.hand[loc(payer)]) == LAB["peers"](payer).index(D)
                cases[f"{gap}/{payer}/omit"] = save_cut(before, loc, step)
                after = copy.deepcopy(before)
                permit(after, [loc(payer)])
                cases[f"{gap}/{payer}/pay"] = save_cut(after, loc, step)
                if payer == DRIVE:
                    deposit = copy.deepcopy(before)
                    admit(deposit, {loc(D): 1}, limit=0)
                    cases[f"{gap}/{payer}/deposit"] = save_cut(deposit, loc, step)
    for run in cases.values():
        for books in (run["science"], *run["work"].values(), *run["power"].values()):
            sites.update(books)
    return {"cases": cases, "rosters": {s: list(LAB["peers"](int(s))) for s in sites}}


if __name__ == "__main__":
    if not __debug__ or set(sys.argv[1:]) - {"--record"}:
        raise SystemExit("Run with assertions enabled. --record creates the archive.")
    step = LAB["radial_step"]()[4]
    cases = collect(15, step)
    assert cases == collect(16, step)
    raw = json.dumps(cases, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if "--record" in sys.argv and not path.exists():
        with path.open("xb") as target:
            target.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print(f"{len(cases['cases'])} science cuts matched on both collars.")
