"""Buy reciprocal clock marks and locally triggered return reports on the native release."""

import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
COMMON = run_path(str(HERE.parent / "common.py"))
LAB, G, PAY = COMMON["LAB"], COMMON["G"], COMMON["PAY"]
BUYER, PARTNER = 195, 240
CLOCK_PERIOD = {BUYER: 3, PARTNER: 4}


def capture(dose, hold, reverse=False):
    bank, _, _, _ = LAB["mount"](dose, COMMON["PATH"], skip_first=True)
    bank = G["reserve"](bank, {BUYER: 200, PARTNER: 150})
    start = bank.debit + bank.credit
    initial_funding = {key: len(v) for key, v in bank.funding_log.items()}

    def purchase(station, size):
        assert bank.stock[station] >= 1
        G["advance_reserved"](bank, {station: size}, limit=0)
        assert PAY["mounted"](bank, [station] * size) == 0
        # A collector at each outlet takes only the purchased deposits.
        for payee in bank.a.near[station]:
            for _ in range(size // 3):
                LAB["park"](bank, int(payee))

    def clocks(opportunity):
        for station, period in CLOCK_PERIOD.items():
            if opportunity % period == 0:
                purchase(station, 3)

    for opportunity in range(73):
        clocks(opportunity)
    assert PAY["mounted"](bank, [BUYER]) == 0
    assert bank.stock[PARTNER] == 2
    G["advance_reserved"](bank, [PARTNER], limit=0)
    assert PAY["mounted"](bank, [PARTNER, PARTNER]) == 0
    assert int(bank.stock[BUYER]) == int(bank.stock[197]) == 2
    purchase(BUYER, 6)

    for opportunity in range(1, 85):
        active = np.flatnonzero(bank.stock[: bank.a.sink] >= 2)
        if len(active):
            previously = int(bank.debit[BUYER] + bank.credit[BUYER])
            if hold != "neither" and opportunity <= 18:
                held = 197 if hold == "reference" else BUYER
                moving = [int(u) for u in active if u != held]
                assert len(moving) == 1 and held in active
                assert PAY["mounted"](bank, moving) == 0
            else:
                # A first empty native lane may precede the next paid lane.
                # It grants neither a propagation opportunity nor a clock purchase.
                for _ in range(2):
                    before = bank.debit[active].copy()
                    G["advance_reserved"](bank, limit=1, reverse=reverse)
                    if (bank.debit[active] > before).any():
                        break
                else:
                    raise AssertionError("Ready sources made no payment")
            new = bank.words(BUYER)[previously:].copy()
            for w in new:
                tag = int(w) & 7
                if tag < 3:
                    continue
                payer = int(bank.a.priority[BUYER, tag - 3])
                assert payer in (152, 242)
                LAB["park"](bank, BUYER)
                purchase(BUYER, 6)
        clocks(opportunity)
    assert (bank.stock[: bank.a.sink] < 2).all()
    funds = {str(u): [] for u in CLOCK_PERIOD}
    for (u, index), amounts in sorted(bank.funding_log.items()):
        new = amounts[initial_funding.get((u, index), 0) :]
        if new:
            funds[str(u)].append([index - int(start[u]), *new])
    return {"receipts": PAY["words"](bank, start), "funding": funds}


def main():
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions; --record creates a new archive.")
    archive = HERE / "books.json.gz"
    runs = {}
    for dose in (354, 355):
        runs[str(dose)] = {}
        for hold in ("neither", "reference", "science"):
            data = capture(dose, hold)
            assert capture(dose, hold, reverse=True) == data
            runs[str(dose)][hold] = data
    raw = json.dumps(runs, sort_keys=True, separators=(",", ":")).encode()
    if sys.argv[1:] and not archive.exists():
        with archive.open("xb") as file:
            file.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(archive.read_bytes()) == raw
    print("Reproduced six native dual-clock trials under both service enumerations.")


if __name__ == "__main__":
    main()
