"""Run the supplied clock pair and the free releases on reference repair."""

from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE / "acquire.py"))
PLAN = run_path(str(HERE / "paired_plan.py"))
A = LAB["A"]


def local(bank):
    return [int(bank.mask[2]), bank.page[2].tolist()]


def additions(start, bank):
    cut = start.credit + start.debit
    return {str(h): bank.words(h)[cut[h]:].tobytes().hex()
            for h in np.flatnonzero(bank.credit + bank.debit != cut)}


def instruments(start, fast, launch, reverse):
    feeder, slow, slot = (22, 11, 3) if fast == 1 else (4, 1, 5)
    grants = {fast: 270, feeder: 270}
    assert all(start.stock[h] == 1 for h in (1, 2, 11, feeder))
    # Leave spare capacity as in motor.py. The independent closed-bank
    # prediction sends every clock deposit onward, unlike these collectors.
    # Check the open balances here and by a second ticket ledger in the reader.
    bank = A["reserve"](start, grants | {2: 2})
    A["advance_reserved"](bank, grants, limit=0)
    count = 0
    released = False
    answer = None
    while not bank.settled:
        debit = bank.debit.copy()
        cut = int(bank.credit[2] + bank.debit[2])
        bank.advance(limit=1, reverse=reverse)
        for h in (fast, feeder, slow):
            sent = int(bank.debit[h] - debit[h])
            if not sent:
                continue
            for op in bank.words(h)[-sent:]:
                v = int(bank.a.near[h, int(op) % 8])
                if h == feeder and v == slow:
                    continue
                assert v != bank.a.sink and bank.stock[v] > 0
                bank.stock[v] -= 1
                bank.stock[bank.a.sink] += 1
        for op in bank.words(2)[cut:]:
            tag = int(op) % 8
            count += tag == slot
            if tag == 4:
                assert released and answer is None
                answer = local(bank)
        if launch and not released and count == 11:
            A["advance_reserved"](bank, {2: 1}, limit=0)
            released = True
    assert (answer is not None) == released == launch
    assert bank.remaining == {2: 2 - int(launch)}
    expected = start.stock.copy()
    expected[bank.a.sink] += 540 + int(launch)
    assert np.array_equal(bank.stock, expected)
    assert np.all(bank.stock >= 0) and np.all(bank.stock[:-1] <= 1)
    return {"words": additions(start, bank), "answer": answer}


def capture(source, order, reverse):
    bank = A["reserve"](source, {order[0]: 1})
    for i, h in enumerate(PLAN["LABELS"]):
        bank.mask[h] = 1 << i
    A["advance_reserved"](bank, {order[0]: 1}, reverse=reverse)
    prep = [additions(source, bank)]
    for h in order[1:]:
        bank, pages = LAB["shot"](bank, h, 1, reverse=reverse)
        prep.append(pages)
    free, words = LAB["shot"](bank, 2, 1, reverse=reverse)
    assert free.settled and bank.settled
    row = {"prep": prep, "free": words, "answer": local(free)}
    for fast in (1, 11):
        row[str(fast)] = instruments(bank, fast, True, reverse)
        row[str(fast)]["alone"] = instruments(bank, fast, False, reverse)["words"]
    return row


def main(record):
    base = LAB["opening"](LAB["PRE"]["KEY"])
    books, trials = PLAN["passages"]()
    starts = []
    for reverse in (False, True):
        start, entries = LAB["shot"](base, 3, 96, reverse=reverse)
        assert books == entries
        starts.append(start)
    result = {}
    for i, order in enumerate(trials, 1):
        row = capture(starts[0], order, False)
        assert row == capture(starts[1], order, True)
        result["/".join(map(str, order))] = row
        if i % 50 == 0:
            print(i, "matched preparations", flush=True)
    LAB["save"](HERE / "paired.json.gz", result, record)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. Use --record only on first acquisition.")
    main(bool(sys.argv[1:]))
