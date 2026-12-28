"""Native conditional reporter and cyclic turns between continuing target readings."""

from collections import Counter
import gzip
import json
from pathlib import Path
import runpy
import sys

HERE = Path(__file__).resolve().parent
LAB = runpy.run_path(str(HERE.parent / "acquire.py"))
prepare, Settlement, replace, np = (LAB[k] for k in ("prepare", "Settlement", "replace", "np"))
reserve, admit, pay, records, assay, drive = (
    LAB[k] for k in ("reserve", "admit", "pay", "records", "assay", "drive")
)


def incoming(word, priority):
    return [priority[x-3] for x in bytes.fromhex(word) if x >= 3]


def report(parent, accept):
    funded = reserve(parent, {11: 4, 5: 2})
    admit(funded, {11: 4, 5: 2}, limit=0)
    before = funded.credit + funded.debit
    for sender in ((5, 11) if accept else (11, 5)):
        pay(funded, sender, 1 if sender == 5 else 3)
    return funded, records(funded, before)


def stage(parent, k, priority):
    funds = {25: 10, 16: 10, 0: 4}
    active = reserve(parent, funds)
    admit(active, funds, limit=0)
    start = active.credit + active.debit
    slots = []
    for slot in range(3):
        before = active.credit + active.debit
        count = int(active.credit[5])
        if slot < k:
            pay(active, 25, 3)
            pay(active, 8)
        # Let the mounted interval end on one genuine receipt at 5.
        if active.credit[5] == count:
            pay(active, 16, 3)
        assert active.credit[5] == count+1
        slots.append(records(active, before))
    before_mark = active.credit + active.debit
    pay(active, 0, 3)
    marker = records(active, before_mark)
    assert incoming(marker["5"], priority[5]) == [0]
    after_turns = assay(active)
    bank, science, emitter = drive(active, 10, "burst3")
    return bank, {"slots": slots, "mark": marker, "afterTurns": after_turns, "science": science,
                  "emission": emitter, "after": assay(bank), "complete": records(bank, start)}


def collect(reverse):
    a = prepare(0, seed=1879, placement=1, stock=1, reverse_priority=reverse)
    doors = LAB["station_map"](a)
    priority = a.priority[:38].tolist()
    hand = a.hand.copy()
    hand[8] = doors[8].index(25)
    hand[5] = doors[5].index(0)
    initial = Settlement(replace(a, stock=np.zeros_like(a.stock), hand=hand, mask=a.mask*0))
    initial.advance()
    cases = {}
    for dose in (1, 2, 3):
        grants = {u: 1 for u in (12, 18, 24)[:3-dose]}
        grants[8] = dose
        opening = reserve(initial, grants)
        admit(opening, grants)
        first, science, emitter = drive(opening, 1, "burst3")
        payers = incoming(science["5"], priority[5])
        assert Counter(payers) == {0:1, 16:12, 8:1}
        # The original calibration identifies zero at credit 11. This reporter
        # sees the timed waveform at 5 and has no argument naming the target.
        accepted = payers.index(8) + 1 != 11
        ready, coarse = report(first, accepted)
        reply = incoming(coarse["0"], priority[0])
        assert reply in ([5,11], [11,5])
        feedback = int(reply == [5,11])
        programs = {"none":(0,), "one":(1,), "two":(2,), "three":(3,),
                    "one-then-two":(1,2), "three-then-none":(3,0), "feedback":(feedback,)}
        trials = {}
        for label, turns in programs.items():
            current = ready
            stages = []
            for k in turns:
                current, run = stage(current, k, priority)
                stages.append(run)
            trials[label] = {"stages": stages, "whole": records(current, opening.credit+opening.debit)}
        filters = {}
        for k in range(3):
            rotated, forward = stage(first, k, priority)
            arrivals = incoming(forward["science"]["5"], priority[5])
            result = arrivals.index(8)+1 != 11
            reported, words = report(rotated, result)
            restored, backward = stage(reported, (-k)%3, priority)
            filters[str(k)] = {"forward":forward, "coarse":words, "backward":backward,
                               "whole":records(restored, opening.credit+opening.debit)}
        cases[str(dose)] = {"filters": filters, "opening": records(opening, initial.credit+initial.debit),
                             "first": science, "firstEmission": emitter, "coarse": coarse,
                             "afterReport": assay(ready), "trials": trials}
    return {"doors": doors, "priority": priority, "cases": cases}


if __name__ == "__main__":
    if not __debug__ or set(sys.argv[1:]) - {"--record"}:
        raise SystemExit("Run with assertions enabled. --record saves the archive.")
    raw = json.dumps({p: collect(p == "reversed") for p in ("ordinary", "reversed")},
                     sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if sys.argv[1:] == ["--record"]:
        path.write_bytes(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print("Replicated coarse reports, zero through three turns, composition and feedback on both priorities.")
