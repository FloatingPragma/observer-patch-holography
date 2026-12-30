"""Price local door surveys, transfer their settings and record a fresh source-free release."""

from pathlib import Path
from runpy import run_path
from collections import Counter
import gzip
import json
import sys

HERE = Path(__file__).resolve().parent
REF = run_path(str(HERE.parent / "reference/common.py"))
G, PAY = REF["G"], REF["PAY"]
LAB = REF["LAB"]
BASE = LAB["BASE"]
SITES = (415, 419, 486, 559, 628)
SURVEY = (352, *SITES)
# The public calibration histories' five next payees, in SITES order.
SETTINGS = {354: (482, 482, 419, 486, 555), 355: (352, 356, 421, 636, 711)}
DOSES = (354, 355, 356, 358)
BUYER, SPARE = 195, 203


def change(parent, mode, dose):
    bank = G["reserve"](parent, {u: 5 for u in SURVEY} | {SPARE: 11})
    before = bank.credit + bank.debit
    if mode == "untouched":
        return bank, {}, {}, {}
    order = []
    first = {}
    costs = Counter()

    def purchase(u):
        # A refused issue writes nothing. The actual grant pays the next issue.
        assert PAY["mounted"](bank, [u]) == 8
        G["advance_reserved"](bank, [u], limit=0)
        assert PAY["mounted"](bank, [u]) == 0
        slot = int(bank.words(u)[-1]) & 7
        assert slot < 3
        dest = int(bank.a.near[u, slot])
        LAB["park"](bank, dest)
        order.append(u)
        costs[u] += 1
        return slot

    for u in SURVEY:
        first[u] = purchase(u)
        assert [purchase(u), purchase(u)] == [(first[u] + i) % 3 for i in (1, 2)]
    if mode != "sham":
        target = 354 if mode == "long" or (mode == "firstOnly" and dose != 354) else 355
        for u, wanted in zip(SITES, SETTINGS[target]):
            if mode == "firstOnly" and u != 415:
                continue
            slot = bank.a.near[u].tolist().index(wanted)
            for _ in range((slot - first[u]) % 3):
                purchase(u)
    for _ in range(28 - len(order)):
        purchase(SPARE)
    assert len(order) == 28
    return bank, PAY["words"](bank, before), dict(costs), first


def race(bank, reverse):
    assert PAY["mounted"](bank, [BUYER]) == 0
    assert int(bank.stock[240]) == 2
    G["advance_reserved"](bank, [240], limit=0)
    for _ in range(120):
        mark = int(bank.credit[BUYER] + bank.debit[BUYER])
        G["advance_reserved"](bank, limit=1, reverse=reverse)
        for w in bank.words(BUYER)[mark:]:
            w = int(w) & 7
            if w >= 3 and int(bank.a.priority[BUYER, w - 3]) in (152, 242):
                LAB["park"](bank, BUYER)
        if not (bank.stock[: bank.a.sink] >= 2).any():
            return
    raise AssertionError("unfinished race")


def trial(n, mode, with_pilot, reverse=False):
    original, _, _ = BASE["prepared"](202, n)
    assert int(original.stock[BUYER]) == 2
    if with_pilot:
        parent, *rest = LAB["mount"](n, REF["PATH"], skip_first=True)
    else:
        parent = original
    bank, setup, funds, first = change(parent, mode, n)
    assert list(bank.stock[: bank.a.sink]) == list(parent.stock[: bank.a.sink])
    assert (bank.stock[: bank.a.sink] > 1).nonzero()[0].tolist() == [BUYER]
    cut = bank.debit + bank.credit
    if with_pilot:
        race(bank, reverse)
    else:
        G["advance_reserved"](bank, reverse=reverse)
    return dict(
        setup=setup, funds=funds, survey=first, books=PAY["words"](bank, cut)
    ), bank.a


def capture():
    cases, chart = {}, {}
    for n in DOSES:
        base, _, _ = BASE["prepared"](202, n)
        cases[str(n)] = case = dict(preparation=PAY["words"](base), benches={})
        for mode in ("untouched", "sham", "firstOnly", "short", "long"):
            parts = []
            for pilot in (False, True):
                trial1, mesh = trial(n, mode, pilot)
                assert trial(n, mode, pilot, True)[0] == trial1
                parts.append(trial1)
                sites = (
                    set(trial1["books"])
                    | set(trial1["setup"])
                    | set(case["preparation"])
                )
                for u in sites:
                    chart[u] = [
                        mesh.near[int(u)].tolist(),
                        mesh.priority[int(u)].tolist(),
                    ]
            a, b = parts
            for k in ("funds", "survey", "setup"):
                assert a[k] == b[k]
            case["benches"][mode] = dict(**a, combined=b["books"])
    return dict(cases=cases, chart=chart)


if __name__ == "__main__":
    assert __debug__ and sys.argv[1:] in ([], ["--record"])
    path = HERE / "tickets.json.gz"
    raw = json.dumps(capture(), sort_keys=True, separators=(",", ":")).encode()
    if sys.argv[1:] and not path.exists():
        with path.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print("Reproduced two native service enumerations, 40 trials and all setup words.")
