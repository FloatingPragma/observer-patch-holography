"""Spend the same work at two different sites or change one collector's cut."""

from collections import Counter
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE / "acquire_passage.py"))
A = LAB["A"]
PLAN = LAB["PLAN"]
SETTINGS = {"first": (20, 1), "fourth": (20, 4), "eighth": (20, 8), "after": (24, 8)}
READERS = (33, 35, 79)


class Gate:
    """A fixed purchase on a local receipt, with a choice of one deposit to keep."""

    def __init__(self, base, site, keep):
        self.site = site
        self.funds = {site: 21}
        self.keep = keep
        self.trigger = None
        self.cursor = len(base.words(site))
        self.ordinals = Counter()
        self.cuts = []
        self.collected = 0

    @staticmethod
    def readers(bank):
        return {str(h): [int(bank.mask[h]), bank.page[h].tolist(), bank.known[h].tolist()]
                for h in READERS}

    def observe(self, bank):
        home = self.site
        n = int(bank.credit[home]+bank.debit[home])
        if n == self.cursor:
            return
        for op in bank.words(home)[self.cursor:]:
            side = int(op) % 8
            if side >= 3:
                if self.trigger is None:
                    self.trigger = n
                    A["advance_reserved"](bank, self.funds, limit=0)
                continue
            if not self.keep:
                continue
            v = int(bank.a.near[home, side])
            self.ordinals[v] += 1
            if side == 2 and self.ordinals[v] == self.keep:
                continue
            assert v != bank.a.sink and bank.stock[v] > 0
            bank.stock[v] -= 1
            bank.stock[bank.a.sink] += 1
            self.cuts.append([v, int(bank.credit[v])])
            self.collected += 1
        self.cursor = n


def ordinary(start, reverse):
    """No clock or collector. Credit the site on its first receipt only."""
    gate = Gate(start, 20, None)
    bank = A["reserve"](start, {2: 1, **gate.funds})
    A["advance_reserved"](bank, {2: 1}, limit=0)
    while not bank.settled:
        bank.advance(limit=1, reverse=reverse)
        gate.observe(bank)
    assert not gate.collected and np.all(bank.stock[:-1] <= 1)
    if gate.trigger is None:
        # The uncalled budget stayed outside. Compare with a closed settlement.
        bare = LAB["LAB"]["shot"](start, 2, 1, reverse=reverse)[0]
        for field in ("stock", "sent", "credit", "debit", "hand", "mask", "page"):
            assert np.array_equal(getattr(bank, field), getattr(bare, field))
    else:
        assert not bank.remaining
    return {"words": LAB["PAIR"]["additions"](start, bank), "trigger": gate.trigger}


def capture(source, order, dose, reverse):
    start, prep = LAB["purchase"](source, order, reverse)
    row = {"prep": prep, "ordinary": ordinary(start, reverse)}
    for extra in LAB["DOSES"] if order == (77,) else (dose,):
        trials = {}
        for name, (site, keep) in SETTINGS.items():
            controller = Gate(start, site, keep)
            # Retain exactly the local books and the public instrument log.
            run = LAB["release"](start, 7, reverse, extra=extra, gate=controller)
            assert controller.collected == (0 if controller.trigger is None else 21)
            trials[name] = dict(run, trigger=controller.trigger, cuts=controller.cuts)
        row[str(extra)] = trials
    return row


def main(record):
    base = LAB["LAB"]["opening"](PLAN["PRE"]["KEY"])
    books, trials = PLAN["passages"]()
    starts = []
    for reverse in (False, True):
        start, entries = LAB["LAB"]["shot"](base, 3, 96, reverse=reverse)
        assert books == entries
        starts.append(start)
    raw = {}
    for i, order in enumerate(trials):
        dose = LAB["DOSES"][i % len(LAB["DOSES"])]
        row = capture(starts[0], order, dose, False)
        assert row == capture(starts[1], order, dose, True)
        raw["/".join(map(str, order))] = row
        if i % 50 == 49:
            print(i+1, "matched preparations", flush=True)
    LAB["LAB"]["save"](HERE / "gate.json.gz", raw, record)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions and run without arguments.")
    main(bool(sys.argv[1:]))
