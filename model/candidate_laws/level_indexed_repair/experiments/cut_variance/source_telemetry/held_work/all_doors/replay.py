"""Test the price of eight payments to each neighbour of home 10."""

import argparse
from array import array
import ctypes
from dataclasses import replace
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
HELD = HERE.parent
CUT = HELD.parents[1]
sys.path.insert(0, str(CUT.parent / "source_cone_geometry/pulse_diamond"))
from read import after_source, book, incidence, load  # noqa: E402

OPENING = 1500
MASKS = (0, 4, 8, 12)
DOSES = (6, 7, 8)
# Bits 2 and 4 are mutually exclusive replies from home 4 on these sources.
# Their conjunction is free for the final payment on each door.
END = 2 | 4
PAYER = 10


def set_up(mask, previous, opening):
    import numpy as np

    sys.path.insert(0, str(HELD))
    from measure import (
        Settlement,
        advance_reserved,
        checkpoint,
        grants,
        hold,
        prepare,
        reserve,
        since,
    )

    settings = prepare(202, seed=OPENING, stock=4, reverse_priority=True)
    cold = Settlement(replace(settings, mask=np.zeros_like(settings.mask))).advance()
    donors = grants(mask, opening["sourcePairs"], "location")
    bank = reserve(cold, donors + [0] * 32)
    start = checkpoint(bank)
    advance_reserved(bank, donors, limit=0)
    hold(bank, donors)
    assert since(bank, start) == previous["source"][f"{mask}/early"]
    start = checkpoint(bank)
    advance_reserved(bank, [0] * 32, limit=0)
    bank.mask[0] |= 1
    hold(bank, [0] * 32, ask=True)
    assert since(bank, start) == previous["arms"][f"{mask}/early/ask"]["query"]
    return bank


def expose(bank, dose):
    from measure import (
        FIELDS,
        View,
        advance_reserved,
        checkpoint,
        native,
        pay,
        reserve,
        since,
    )

    trial = reserve(bank, {PAYER: dose + 3})
    start = checkpoint(trial)
    advance_reserved(trial, {PAYER: dose}, limit=0)
    # One permission at a time. The registered resident reserve can decline
    # service (status 8); the assay stores only the resulting paid words.
    view = View(*(getattr(trial, key).ctypes.data for key in FIELDS))
    action = array("i", [PAYER])
    for _ in range(24):
        status = native().mounted(
            ctypes.byref(view),
            trial.a.sink,
            trial.a.bea,
            trial.front.shape[1],
            action.buffer_info()[0],
            1,
        )
        if status not in (0, 8):
            raise RuntimeError(f"unexpected mounted payment status {status}")
    advance_reserved(trial, {PAYER: 3}, limit=0)
    assert int(trial.mask[PAYER]) & END != END
    trial.mask[PAYER] |= END
    pay(trial, array("i", [PAYER]) * 3)
    return since(trial, start)


def score(raw, mask, previous, opening):
    sites = {int(h): v for h, v in opening["sites"].items()}
    sources = book(previous["source"][f"{mask}/early"])
    query = book(previous["arms"][f"{mask}/early/ask"]["query"])
    state = after_source(after_source(sites, sources), query)
    payees = state[PAYER]["near"]
    assert len(set(payees)) == 3 and all(h in sites for h in payees)
    words = book(raw)
    records, _, _, issues, receipts, _, _ = incidence(state, words)
    assert issues.keys() == receipts.keys() and set(words) == {PAYER, *payees}
    assert all(t[0] == PAYER for t in issues)
    counts = []
    for h in payees:
        row = [r for r in records if r[0] == h]
        assert all(r[3] >= 3 for r in row)
        assert [(r[5] & END) == END for r in row] == [False] * (len(row) - 1) + [True]
        counts.append(len(row) - 1)
    return counts


def run(acquire, record):
    prior = load(HELD / "books.json.gz")[str(OPENING)]
    opening = load(CUT / f"books-202-{OPENING}.json.gz")
    path = HERE / "books.json"
    books = {} if acquire else json.loads(path.read_bytes())
    assert acquire or set(books) == {
        f"{mask}/{dose}" for mask in MASKS for dose in DOSES
    }
    for mask in MASKS:
        bank = set_up(mask, prior, opening) if acquire else None
        for dose in DOSES:
            key = f"{mask}/{dose}"
            if acquire:
                books[key] = expose(bank, dose)
            counts = score(books[key], mask, prior, opening)
            assert all(n <= 8 for n in counts)
            assert (counts == [8, 8, 8]) == (dose >= (7 if mask == 0 else 8))
            print(f"setting {mask}, {dose} new units: {counts}")
    wire = json.dumps(books, sort_keys=True, indent=2) + "\n"
    if record:
        path.write_text(wire)
    assert path.read_text() == wire


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--native", action="store_true")
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("verification requires assertions")
    run(args.native or args.record, args.record)
