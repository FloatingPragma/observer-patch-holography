"""Record a prepaid native motor, receipt-triggered relays, and both old pilots."""

import gzip
import json
import sys
from pathlib import Path
from runpy import run_path

import numpy as np

HERE = Path(__file__).resolve().parent
FINE = run_path(str(HERE.parent / "acquire.py"))
CLOCK = FINE["CLOCK"]
LAB, G, PAY = CLOCK["LAB"], CLOCK["G"], CLOCK["PAY"]
P, Q, R = 195, 240, 293
MODES = ("dark", "steady", "pause")


def capture(dose, mode, reverse=False):
    assert mode in MODES
    original, _, _, _ = LAB["mount"](dose, CLOCK["COMMON"]["PATH"], skip_first=True)
    changed, _, _, _ = FINE["OLD"]["PREP"]["change"](original, "short", dose)
    budget = 0 if mode == "dark" else 47 * (73 + 84)
    bank = G["reserve"](changed, {P: 255, Q: 150 + 2 * (budget // 3 + 1), R: budget})
    start = bank.debit + bank.credit
    existing = {key: len(v) for key, v in bank.funding_log.items()}
    assert bank.stock[R] == 1 and Q in bank.a.near[R] and P in bank.a.near[Q]
    if budget:
        G["advance_reserved"](bank, {R: budget}, limit=0)

    def buy(station, size):
        G["advance_reserved"](bank, {station: size}, limit=0)
        assert PAY["mounted"](bank, [station] * size) == 0
        for target in bank.a.near[station]:
            for _ in range(size // 3):
                LAB["park"](bank, int(target))

    def motor(count):
        for _ in range(count):
            assert bank.stock[R] > 1
            assert PAY["mounted"](bank, [R]) == 0
            tag = int(bank.words(R)[-1]) & 7
            assert tag < 3
            target = int(bank.a.near[R, tag])
            if target != Q:
                LAB["park"](bank, target)
                continue
            # One received unit pays the first issue. The independent relay
            # escrow supplies two more; its full turn restores 240's door.
            G["advance_reserved"](bank, {Q: 2}, limit=0)
            assert PAY["mounted"](bank, [Q] * 3) == 0
            for target in bank.a.near[Q]:
                LAB["park"](bank, int(target))

    def clocks(slot, post=False):
        if budget:
            count = 47
            if post and mode == "pause" and slot in (19, 21):
                count = 0 if slot == 19 else 94
            motor(count)
        if slot % 2 == 0:
            buy(P, 3)
        if slot % 4 == 0:
            buy(Q, 3)

    for slot in range(73):
        clocks(slot)
    assert PAY["mounted"](bank, [P]) == 0 and bank.stock[Q] == 2
    G["advance_reserved"](bank, {Q: 1}, limit=0)
    assert PAY["mounted"](bank, [Q, Q]) == 0
    assert bank.stock[P] == bank.stock[197] == 2
    buy(P, 6)
    for slot in range(1, 85):
        # The selected motor holds its unspent balance behind a shutter.
        # Service all other active science/reference stations in the native
        # lane, then operate the independent motor and both older instruments.
        active = [int(u) for u in np.flatnonzero(bank.stock[: bank.a.sink] > 1) if u != R]
        if active:
            assert len({u % 2 for u in active}) == 1
            assert all(bank.stock[u] == 2 for u in active)
            before = int(bank.debit[P] + bank.credit[P])
            assert PAY["mounted"](bank, active[::-1] if reverse else active) == 0
            for word in bank.words(P)[before:].copy():
                tag = int(word) & 7
                if tag >= 3:
                    assert int(bank.a.priority[P, tag - 3]) in (242, 152)
                    LAB["park"](bank, P)
                    buy(P, 6)
        clocks(slot, post=True)
    assert bank.stock[R] == 1 and (bank.stock[: bank.a.sink] < 2).all()
    funds = {str(u): [] for u in (P, Q, R)}
    for (u, version), amounts in sorted(bank.funding_log.items()):
        for added in amounts[existing.get((u, version), 0):]:
            funds[str(u)].append([int(version - start[u]), added])
    books = PAY["words"](bank, start)
    chart = {
        u: [bank.a.near[int(u)].tolist(), bank.a.priority[int(u)].tolist()]
        for u in books
    }
    return {"receipts": books, "funding": funds}, chart


def main():
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions; --record creates a new archive.")
    ledger = {"runs": {}, "chart": {}}
    for dose in (356, 358):
        rows = {}
        for mode in MODES:
            trial, chart = capture(dose, mode)
            assert capture(dose, mode, reverse=True) == (trial, chart)
            assert all(ledger["chart"].get(k, value) == value for k, value in chart.items())
            ledger["chart"].update(chart)
            rows[mode] = trial
        ledger["runs"][str(dose)] = rows
    raw = json.dumps(ledger, sort_keys=True, separators=(",", ":")).encode()
    archive = HERE / "books.json.gz"
    if sys.argv[1:] and not archive.exists():
        with archive.open("xb") as file:
            file.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(archive.read_bytes()) == raw
    print("Reproduced six native trials in both within-lane service orders.")


if __name__ == "__main__":
    main()
