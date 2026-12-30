"""Redeem a returned job at the arrival of a refundable reference marker."""

from collections import Counter
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
REF = run_path(str(HERE.parent / "common.py"))
G, PAY, LAB = REF["G"], REF["PAY"], REF["LAB"]
PHASE = run_path(str(HERE.parents[1] / "phase_source/acquire.py"))
BUYER, ISSUER = 195, 240
ACK = (152, 117, 154, 197, ISSUER)


def cut(bank):
    return bank.credit + bank.debit


def arrived(bank, station, baseline):
    return [
        int(bank.a.priority[station, word - 3])
        for raw in bank.words(station)[baseline[station] :]
        if 3 <= (word := int(raw) & 7) < 6
    ]


def until_sale(bank, when, order, reverse):
    start = cut(bank)
    start_debit = int(bank.debit[BUYER])
    assert PAY["mounted"](bank, [BUYER]) == 0
    G["advance_reserved"](bank, [ISSUER], limit=0)
    # Apart from the receiving latch and the specified branch hold, make every
    # job of the active lane available. These branches have disjoint interiors.
    lane = int(bank.progress[0]) % 2
    for _ in range(320):
        payers = arrived(bank, BUYER, start)
        if 152 in payers and (when == "marker" or 242 in payers):
            return PAY["words"](bank, start)
        ready = np.flatnonzero(bank.stock[lane : bank.a.sink : 2] >= 2) * 2 + lane
        for u in ready[::-1] if reverse else ready:
            if u == BUYER and bank.debit[BUYER] - start_debit >= 2:
                continue
            if (
                u == 197
                and order == "scienceFirst"
                and 242 not in payers
                or u == 242
                and order == "pilotFirst"
                and 152 not in payers
            ):
                continue
            jobs = min(3, int(bank.stock[u]) - 1)
            assert PAY["mounted"](bank, [int(u)] * jobs) == 0
        lane = 1 - lane
    raise AssertionError("The marker did not complete the registered race.")


def try_two(bank, station):
    before = cut(bank)
    accepted = 0
    for _ in range(2):
        status = PAY["mounted"](bank, [station])
        if status == 8:
            break
        assert status == 0
        accepted += 1
    return {"accepted": accepted, "books": PAY["words"](bank, before)}


def sale(dose, mode, when, order, replace, reverse=False):
    bank, *_ = LAB["mount"](dose, REF["PATH"], skip_first=True)
    bank, *_ = PHASE["change"](bank, mode, dose)
    bank = G["reserve"](bank, {u: 3 for u in (*ACK[:-1], BUYER)})
    race = until_sale(bank, when, order, reverse)
    if replace:
        G["advance_reserved"](bank, [BUYER], limit=0)
    local = try_two(bank, BUYER)
    before = cut(bank)
    grants = Counter()
    # Only the refund at the first relay can start this four-hop notice. On
    # intermediate side doors, buy alignment only after paying the first job.
    for u, v in zip(ACK, ACK[1:]):
        for j in range(3):
            if j:
                G["advance_reserved"](bank, [u], limit=0)
                grants[u] += 1
            assert PAY["mounted"](bank, [u]) == 0
            tag = int(bank.words(u)[-1]) & 7
            if int(bank.a.near[u, tag]) == v:
                break
        else:
            raise AssertionError("Notice missed the designated neighbour")
    notice = PAY["words"](bank, before)
    assert arrived(bank, ISSUER, before) == [197]
    bid = LAB["BASE"]["buy"](bank, ISSUER, 2)
    remote = try_two(bank, ISSUER)
    return dict(
        race=race,
        local=local,
        notice=notice,
        alignment=dict(grants),
        remote=remote,
        bid=bid,
        replacement=int(replace),
    ), bank.a


def settings():
    for dose in (354, 355):
        for order in ("ordinary", "scienceFirst", "pilotFirst"):
            yield dose, "untouched", "marker", order, False
        yield dose, "untouched", "both", "ordinary", False
    yield 354, "untouched", "marker", "ordinary", True
    for dose in (356, 358):
        for setting in ("long", "short"):
            yield dose, setting, "marker", "ordinary", False


def capture():
    rows, chart = {}, {}
    for args in settings():
        row, mesh = sale(*args)
        assert row == sale(*args, reverse=True)[0]
        rows["/".join(map(str, args))] = row
        for books in (
            row["race"],
            row["local"]["books"],
            row["notice"],
            row["remote"]["books"],
            row["bid"]["books"],
        ):
            for u in books:
                chart[u] = [mesh.near[int(u)].tolist(), mesh.priority[int(u)].tolist()]
    return dict(cases=rows, chart=chart)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Run with assertions. Use --record to create a new archive.")
    path = HERE / "books.json.gz"
    raw = json.dumps(capture(), sort_keys=True, separators=(",", ":")).encode()
    if sys.argv[1:] and not path.exists():
        with path.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    for name, row in json.loads(raw)["cases"].items():
        print(name, row["local"]["accepted"], row["remote"]["accepted"])
