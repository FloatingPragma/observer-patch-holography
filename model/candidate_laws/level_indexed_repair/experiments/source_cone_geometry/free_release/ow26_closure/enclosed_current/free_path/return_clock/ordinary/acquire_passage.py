"""Two local clocks, one stopped by its own first receipt."""

from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
PAIR = run_path(str(HERE / "acquire_pair.py"))
LAB = PAIR["LAB"]
PLAN = PAIR["PLAN"]
A = LAB["A"]


DOSES = (1, 3, 7, 17, 29)


def release(start, after, reverse, *, keep=False, extra=0, gate=None):
    """Only 2 sees 'after'. Only the local book at 52 can stop its refills."""
    assert all(start.stock[h] == 1 for h in (1, 2, 52))
    assert not (keep and extra)
    limit = 48
    triggered = False
    budget = 3*(limit + extra)
    funds = {1: 270, 2: 2, 52: budget}
    if gate is not None:
        funds.update(gate.funds)
    bank = A["reserve"](start, funds)
    A["advance_reserved"](bank, {1: 270, 52: 3}, limit=0)
    turns = refund = 0
    launch = False
    snapshot = None
    while not bank.settled:
        cuts = {h: len(bank.words(h)) for h in (1, 2, 52)}
        bank.advance(limit=1, reverse=reverse)
        if gate is not None:
            gate.observe(bank)
        for h in (1, 52):
            if h == 52 and turns == limit:
                continue
            paid = [int(x) % 8 for x in bank.words(h)[cuts[h]:] if int(x) % 8 < 3]
            if not paid:
                continue
            assert sorted(paid) == [0, 1, 2]
            for door in paid:
                v = int(bank.a.near[h, door])
                assert v != bank.a.sink and bank.stock[v] > 0
                bank.stock[v] -= 1
                bank.stock[bank.a.sink] += 1
            if h == 52:
                turns += 1
        if not keep and not triggered and turns < limit and bank.credit[52] > start.credit[52]:
            triggered = True
            limit = turns + extra
            assert budget - bank.remaining[52] == 3*turns + 3
            if not extra:
                # The last refill has not paid yet. Cancel that unused turn.
                assert bank.stock[52] >= 5
                refund = 3
                bank.stock[52] -= refund
                bank.stock[bank.a.sink] += refund
        for op in bank.words(2)[cuts[2]:]:
            if int(op) % 8 == 4:
                assert launch and snapshot is None
                snapshot = PAIR["local"](bank)
        if after and not launch and bank.credit[2] - start.credit[2] == after:
            A["advance_reserved"](bank, {2: 1}, limit=0)
            launch = True
        if turns < limit:
            # Only renew after a complete new local turn. Unused escrow stays out.
            if any(int(x) % 8 < 3 for x in bank.words(52)[cuts[52]:]):
                A["advance_reserved"](bank, {52: 3}, limit=0)
    assert launch == bool(after) and (snapshot is not None) == launch
    assert turns == limit and budget - bank.remaining[52] == 3*turns + refund
    expected = start.stock.copy()
    expected[bank.a.sink] += 270 + 3*turns + refund
    if gate is not None:
        expected[bank.a.sink] += gate.collected
    if launch:
        expected[43] += 1
    assert np.array_equal(bank.stock, expected)
    trial = {"words": PAIR["additions"](start, bank), "answer": snapshot,
             "turns": turns, "refund": refund}
    if gate is not None:
        trial["readers"] = gate.readers(bank)
    return trial


def purchase(source, order, reverse):
    start = A["reserve"](source, {order[0]: 1})
    for i, h in enumerate(PLAN["LABELS"]):
        start.mask[h] = 1 << i
    A["advance_reserved"](start, {order[0]: 1}, reverse=reverse)
    prep = [PAIR["additions"](source, start)]
    for h in order[1:]:
        start, entries = LAB["shot"](start, h, 1, reverse=reverse)
        prep.append(entries)
    return start, prep


def capture(source, order, reverse, dose):
    start, prep = purchase(source, order, reverse)
    result = {"prep": prep}
    if dose:
        for extra in DOSES if order == (77,) else (dose,):
            result[str(extra)] = release(start, 7, reverse, extra=extra)
        return result
    for after in (0, 7, 13):
        result[str(after)] = release(start, after, reverse)
    if order == (77,):
        result["continue"] = release(start, 7, reverse, keep=True)
    return result


def main(record, delays):
    base = LAB["opening"](PLAN["PRE"]["KEY"])
    books, trials = PLAN["passages"]()
    starts = []
    for reverse in (False, True):
        start, entries = LAB["shot"](base, 3, 96, reverse=reverse)
        assert books == entries
        starts.append(start)
    raw = {}
    for i, order in enumerate(trials, 1):
        dose = DOSES[(i-1) % len(DOSES)] if delays else 0
        row = capture(starts[0], order, False, dose)
        assert row == capture(starts[1], order, True, dose)
        raw["/".join(map(str, order))] = row
        if i % 50 == 0:
            print(i, "matched preparations", flush=True)
    name = "delay.json.gz" if delays else "passage.json.gz"
    LAB["save"](HERE / name, raw, record)


if __name__ == "__main__":
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--delays", action="store_true")
    parser.add_argument("--record", action="store_true")
    options = parser.parse_args()
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main(options.record, options.delays)
