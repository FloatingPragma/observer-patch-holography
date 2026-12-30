"""Date the original source-5 job at its first two nested returns."""

from dataclasses import replace
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
FLIGHT = run_path(str(HERE.parents[1] / "acquire.py"))
A = FLIGHT["A"]
LAW = next(p for p in HERE.parents if (p / "engine.py").is_file())
PAY = run_path(str(LAW / "experiments/outer_binding/local_work/acquire.py"))
P, Q = 9, 18


def opening():
    mesh = A["prepare"](202, seed=1477)
    residents = np.zeros_like(mesh.stock)
    residents[list(A["layers"](mesh))] = 1
    blank = A["Settlement"](
        replace(mesh, stock=residents, mask=np.zeros_like(mesh.mask))
    ).advance()
    active, pages = FLIGHT["shot"](blank, 5, 96)
    known = FLIGHT["load"](HERE.parents[2] / "projected/neighbours.json.gz")
    original = FLIGHT["load"](HERE.parents[2] / "books.json.gz")["202/1477"]
    expected = (
        original["books"]["displaced/96"]
        if original["displaced"] == 5
        else known["202/1477"]["5"]["96"]
    )
    assert expected == pages
    return active


def capture(active, hold, reverse=False):
    bank = A["reserve"](active, {P: 150, Q: 150})
    cut = bank.debit + bank.credit
    old_funding = {key: len(v) for key, v in bank.funding_log.items()}

    def turn(u, units):
        assert bank.stock[u] >= 1
        A["advance_reserved"](bank, {u: units}, limit=0)
        assert PAY["mounted"](bank, [u] * units) == 0
        for v in bank.a.near[u]:
            assert v != bank.a.sink and bank.stock[v] >= units // 3
            bank.stock[v] -= units // 3
            bank.stock[bank.a.sink] += units // 3

    def clocks(slot):
        if slot % 3 == 0:
            turn(P, 3)
        if slot % 4 == 0:
            turn(Q, 3)

    for slot in range(73):
        clocks(slot)
    A["advance_reserved"](bank, [P], limit=0)
    slot = 72
    for j, (payer, payee) in enumerate(((9, 18), (18, 35), (35, 18), (18, 9))):
        if j:
            slots = 12 + (24 if hold == payer and j >= 2 else 0)
            for s in range(slot + 1, slot + slots + 1):
                clocks(s)
            slot += slots
        old_debit, old_credit = bank.debit.copy(), bank.credit.copy()
        for _ in range(2):
            A["advance_reserved"](bank, limit=1, reverse=reverse)
            if np.any(bank.debit != old_debit):
                break
        assert np.flatnonzero(bank.debit - old_debit).tolist() == [payer]
        assert np.flatnonzero(bank.credit - old_credit).tolist() == [payee]
        if j in (1, 2):
            turn(Q, 6)
    # Close both final bins while the buyer holds its returned job, then let
    # that original job settle freely; check its complete tape in the reader.
    for s in range(slot + 1, slot + 13):
        clocks(s)
    bank.advance(reverse=reverse)
    assert bank.settled
    funding = {str(u): [] for u in (P, Q)}
    for (u, pos), amounts in sorted(bank.funding_log.items()):
        new = amounts[old_funding.get((u, pos), 0) :]
        if new:
            funding[str(u)].append([pos - int(cut[u]), *new])
    return dict(books=PAY["words"](bank, cut), funding=funding)


def main():
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions; --record creates a new archive.")
    active = opening()
    raw_science = FLIGHT["load"](HERE.parents[1] / "held.json.gz")["202/1477"]["5/96/9"]
    assert FLIGHT["shot"](active, P, 1)[1] == raw_science
    data = {}
    for name, site in (("ordinary", None), ("inner", 35), ("outer", 18)):
        trial = capture(active, site)
        assert capture(active, site, reverse=True) == trial
        data[name] = trial
    path = HERE / "books.json.gz"
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    if sys.argv[1:] and not path.exists():
        with path.open("xb") as file:
            file.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print("Three protected echo trials reproduced under both service enumerations.")


if __name__ == "__main__":
    main()
