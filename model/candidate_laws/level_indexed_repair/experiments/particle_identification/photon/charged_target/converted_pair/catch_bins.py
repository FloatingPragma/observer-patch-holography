"""Price three separately receiving contacts at X after the counted optical catch."""

import gzip
from itertools import product
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
OPEN = run_path(str(HERE / "opened_x.py"))
X, N, D, LAB, EXP = (OPEN[k] for k in ("X", "N", "D", "LAB", "EXP"))
BINS = LAB["peers"](X)
DONORS = (32670739, OPEN["B"], 32676871)
assert all(
    set(LAB["peers"](u)) & set(BINS) == {v} for u, v in zip(DONORS, BINS, strict=True)
)


def panel(bank, ids, sites):
    return {u: EXP["assay"](bank, ids, u) for u in sites}


def question(parked, ids, doses, turns):
    sites = (*BINS, *doses)
    funds = [ids[u] for u, n in doses.items() for _ in range(n)]
    bank = LAB["reserve"](parked, funds)
    initial = panel(bank, ids, sites)
    clocks = [int(bank.credit[ids[v]]) for v in BINS]
    LAB["admit"](bank, funds, limit=0)
    tickets = []
    for u, n in turns.items():
        for _ in range(n):
            paid = LAB["paid"](bank, ids, u)
            if paid is None:
                break
            side, receipt = paid
            v = LAB["peers"](u)[side]
            tickets.append([u, v, side, receipt])
    return dict(
        before=initial,
        after=panel(bank, ids, sites),
        tickets=tickets,
        origin=clocks,
        close=[int(bank.credit[ids[v]]) for v in BINS],
    )


def take(width):
    tests = {}
    for turn, case, dest, side in product(
        (1, -1), ("flight", "last"), (X, N), range(3)
    ):
        parked, ids = OPEN["flight"](width, turn, case, dest, assay=False, x_door=side)
        for dose in (1, 2, 3):
            tests[f"{turn}/{case}/{dest}/{side}/{dose}"] = question(
                parked, ids, {X: dose}, {X: dose}
            )
    controls = {}
    bank, ids = OPEN["flight"](width, 1, "flight", X, assay=False)
    measured = panel(bank, ids, DONORS)
    # A settled donor buys its next task with one grant if occupied and
    # two if vacant. Bring every donor to one without allowing a payment.
    prime = [ids[u] for u, (free, cost, _) in measured.items() if cost == 2]
    assert all(not free and cost in (1, 2) for free, cost, _ in measured.values())
    bank = LAB["reserve"](bank, prime)
    LAB["admit"](bank, prime, limit=0)
    for n in product(range(4), repeat=3):
        if sum(n) == 3:
            doses = {u: 3 * k for u, k in zip(DONORS, n, strict=True)}
            controls["".join(map(str, n))] = question(bank, ids, doses, doses)
    return {"tests": tests, "controls": controls}


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    rows = take(3)
    assert rows == take(4)
    raw = json.dumps(rows, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "catch_bins.json.gz"
    if sys.argv[1:] and not path.exists():
        with path.open("xb") as out:
            out.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print("All 72 questions and ten three-deposit standards agree on both collars.")
