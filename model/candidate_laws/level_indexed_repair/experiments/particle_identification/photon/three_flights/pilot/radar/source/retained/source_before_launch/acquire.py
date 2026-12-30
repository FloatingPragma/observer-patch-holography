"""Pay an off-guide source, clear it, then launch a separately funded return."""

from pathlib import Path
from runpy import run_path
import sys
import numpy as np

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE.parent / "common_clock/acquire.py"))
TURN = LAB["TURN"]
SOURCE, RELAY = 1943, 1940
CASES = {
    "none": (0, True),
    "once": (1, True),
    "twice": (2, True),
    "thrice": (3, True),
    "blocked": (2, False),
    "direct": (0, True),
}


def collect(bank, i):
    assert bank.stock[i] >= 1
    bank.stock[i] -= 1
    bank.stock[bank.a.sink] += 1


def volley(bank, loc, admit):
    s, r = loc[SOURCE], loc[RELAY]
    src_payees = LAB["P"]["chart"](SOURCE)
    assert list(bank.near[s]) == [loc[u] for u in src_payees]
    assert bank.stock[s] == bank.stock[r] == 1
    child = LAB["reserve"](bank, {s: 4})
    LAB["advance"](child, {s: 3}, limit=0)
    while child.debit[s] == bank.debit[s]:
        assert not child.settled
        LAB["advance"](child, limit=1)
    assert child.debit[s] == bank.debit[s] + 3
    assert (child.credit - bank.credit).sum() == 3
    for u in src_payees:
        i = loc[u]
        assert child.credit[i] == bank.credit[i] + 1
        if not admit or i != r:
            collect(child, i)
    if admit:
        before = child.credit.copy()
        LAB["advance"](child, limit=1)
        assert child.debit[r] == bank.debit[r] + 1
        (recipient,) = np.flatnonzero(child.credit != before)
        collect(child, recipient)
    LAB["advance"](child)
    assert np.array_equal(child.stock[:-1], bank.stock[:-1])
    return child


def experiments(width):
    rows = {}
    for key, base, loc, _, _ in LAB["openings"](width):
        sector, mask, target = map(int, key.split("/"))
        if mask != 1 or target != 1603:
            continue
        s = loc[SOURCE]
        # Seat the source if this guide did not already prepare its last unit.
        seat = 1 - int(base.stock[s])
        assert seat in (0, 1)
        grants = {s: seat} if seat else {}
        base = LAB["reserve"](base, {s: seat + 1})
        LAB["advance"](base, grants)
        origin = LAB["pages"](base, loc)
        for case, (turns, admit) in CASES.items():
            bank = LAB["reserve"](base, {})
            for _ in range(turns):
                bank = volley(bank, loc, admit)
            if case == "direct":
                for _ in range(2):
                    bank = TURN["discharge"](bank, loc, RELAY)
            source_full = TURN["assay"](bank, loc, SOURCE)
            assert bank.stock[s] == 1
            collect(bank, s)
            assert bank.settled and bank.stock[s] == 0
            rows[f"{sector}/{case}"] = {
                "added_to_seat": seat,
                "prep": TURN["increments"](origin, LAB["pages"](bank, loc)),
                "source_before": source_full,
                "source_after": TURN["assay"](bank, loc, SOURCE),
                "relay_after": TURN["assay"](bank, loc, RELAY),
                "shots": {str(t): LAB["pulse"](bank, loc, t, True) for t in (2, 5)},
                "off": LAB["pulse"](bank, loc, 2, False),
            }
    return rows


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates the initial archive.")
    panel = experiments(2)
    assert panel == experiments(3)
    LAB["archive"]("shots", panel, HERE)
