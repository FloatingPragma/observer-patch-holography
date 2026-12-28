"""Drive the same resident from two independently addressed contacts and time its return."""

import gzip
import json
from pathlib import Path
import runpy
import sys

HERE = Path(__file__).resolve().parent
LAB = runpy.run_path(str(HERE.parent / "acquire.py"))
prepare, Settlement, replace, np = (
    LAB[k] for k in ("prepare", "Settlement", "replace", "np")
)
reserve, admit, pay, records, assay, drive = (
    LAB[k] for k in ("reserve", "admit", "pay", "records", "assay", "drive")
)


def probe(parent, u, v, swap=False):
    budget = {7: 13, 25: 10, 5: 7, 16: 28, 0: 4}
    bank = reserve(parent, budget)
    admit(bank, budget, limit=0)
    start = bank.debit + bank.credit
    slots = []
    groups = [(7, 4, 2 + u), (25, 3, 2 + v)]
    if swap:
        groups.reverse()
    for payer, n, active in [*groups, (5, 2, 2)]:
        for j in range(n):
            previous = bank.credit + bank.debit
            count = int(bank.credit[5])
            if j < active:
                pay(bank, payer, 3)
                pay(bank, 8)
            if bank.credit[5] == count:
                pay(bank, 16, 3)
            assert bank.credit[5] == count + 1
            slots.append(records(bank, previous))
    before = bank.debit + bank.credit
    pay(bank, 0, 3)
    return bank, {
        "slots": slots,
        "mark": records(bank, before),
        "all": records(bank, start),
        "postDrive": assay(bank),
    }


def timed(parent, extra):
    funds = {25: 10, 16: 40}
    bank = reserve(parent, funds)
    admit(bank, funds, limit=0)
    before = bank.credit + bank.debit
    pay(bank, 25, 9)
    emitter = None
    for pilots in (6, 3 + extra, 3):
        pay(bank, 16, 3 * pilots)
        sample = assay(bank)
        old_credit = int(bank.credit[5])
        pay(bank, 8)
        if bank.credit[5] > old_credit:
            assert emitter is None
            emitter = sample
    assert emitter is not None
    return {
        "science": records(bank, before),
        "atEmission": emitter,
        "after": assay(bank),
    }


def collect(reverse):
    a = prepare(0, seed=1879, placement=1, stock=1, reverse_priority=reverse)
    doors = LAB["station_map"](a)
    hand = a.hand.copy()
    hand[8], hand[5] = doors[8].index(25), doors[5].index(0)
    empty = Settlement(
        replace(a, stock=np.zeros_like(a.stock), hand=hand, mask=a.mask * 0)
    )
    empty.advance()
    cases = {}
    for dose in (1, 2, 3):
        grants = {i: 1 for i in (12, 18, 24)[: 3 - dose]}
        grants[8] = dose
        opening = reserve(empty, grants)
        admit(opening, grants)
        assert opening.settled and opening.credit[5] == 0
        measured, first, emitter = drive(opening, 1, "burst3")
        trials = {}
        for u in range(-2, 3):
            for v in range(-1, 2):
                bank, intervention = probe(measured, u, v)
                trials[f"{u}/{v}"] = {
                    **intervention,
                    "standard": timed(bank, 0),
                    "extraPilot": timed(bank, 1),
                }
        cases[str(dose)] = {"first": first, "firstEmission": emitter, "trials": trials}
        if dose == 3:
            other_order = {}
            for u in (-2, -1, 1, 2):
                for v in (-1, 1):
                    bank, intervention = probe(measured, u, v, swap=True)
                    other_order[f"{u}/{v}"] = {
                        **intervention,
                        "standard": timed(bank, 0),
                    }
            cases[str(dose)]["otherOrder"] = other_order
    return {"doors": doors, "priority": a.priority[:38].tolist(), "cases": cases}


if __name__ == "__main__":
    if not __debug__ or set(sys.argv[1:]) - {"--record"}:
        raise SystemExit("Enable assertions. --record saves the archive.")
    raw = json.dumps(
        {p: collect(p == "reversed") for p in ("ordinary", "reversed")},
        separators=(",", ":"),
        sort_keys=True,
    ).encode()
    path = HERE / "books.json.gz"
    if sys.argv[1:] == ["--record"]:
        path.write_bytes(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print(
        "Both independently funded contacts, the doubled swing and the extra-clock control reproduced."
    )
