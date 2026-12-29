"""Admit one additional ordinary grant at a witnessed receipt during the science run."""

import argparse
from dataclasses import replace
import gzip
import json
from pathlib import Path
from runpy import run_path

import numpy as np


HERE = Path(__file__).resolve().parent
CIRCUIT = run_path(str(HERE.parent / "acquire.py"))
EXTERIOR, LAB, BIT = (CIRCUIT[key] for key in ("EXTERIOR", "LAB", "BIT"))
FRESH = CIRCUIT["fresh_words"]
WAKE = run_path(str(EXTERIOR / "check.py"))["LAB"]
ARMS = {"ordinary": (None, None), "at113": (113, 1), "later113": (113, 2),
        "at23": (23, 1)}


def shoot(rig, opening, arm, tagged):
    from continuation import advance_reserved, reserve

    loc, mesh = rig["loc"], rig["mesh"]
    site, when = ARMS[arm]
    staging = [loc(16)] * 6
    extra = [] if site is None else [loc(site)]
    bank = reserve(opening, staging + extra)
    advance_reserved(bank, staging, limit=0)
    reader = loc(113)
    assert not np.any(bank.mask & BIT)
    prefix = {}
    applied = False
    while True:
        credits = int(bank.credit[reader] - opening.credit[reader])
        if credits in (1, 2) and credits not in prefix:
            if credits == 1 or credits == when:
                assert bank.debit[reader] == opening.debit[reader]
            prefix[credits] = {
                k: v.hex() for k, v in FRESH(opening, bank, mesh).items()
            }
            if credits == 1 and tagged:
                bank.mask[reader] |= BIT
            if credits == when:
                advance_reserved(bank, extra, limit=0)
                applied = True
        if bank.settled:
            break
        bank.advance(limit=1)
    assert 1 in prefix and applied == bool(extra) and not bank.remaining
    assert bank.stock[mesh.sink] == opening.stock[mesh.sink]
    return bank, dict(words={k: v.hex() for k, v in FRESH(opening, bank, mesh).items()},
                      cuts=prefix)


def acquire(width):
    rig = LAB["RIG"]["prepare"](width)
    from engine import Settlement

    loc = rig["loc"]
    a, b, c = rig["homes"]
    base, _ = rig["source_bank"]([a])
    hand = base.hand.copy()
    for h, turn in ((b, 1), (c, 1), (30, 2)):
        hand[loc(h)] = (int(hand[loc(h)]) + turn) % 3
    base = Settlement(replace(base.a, stock=base.stock.copy(), hand=hand,
                              mask=base.mask.copy())).advance()
    ext = json.loads(gzip.decompress((EXTERIOR / "books.json.gz").read_bytes()))
    donor_archive = json.loads(gzip.decompress((EXTERIOR.parent / "books.json.gz").read_bytes()))
    roster = {}
    form = LAB["instrument"](rig, roster, set())
    rows = {}
    for name, donor in zip(("B3", "C3"), ext["donors"], strict=True):
        opening, source = form(base, donor, 3, {})
        assert source == donor_archive["rows"][str(donor)]["budgets"]["3"]["shots"]["plain"]
        old = ext["rows"][str(donor)]["trials"]["3"]
        before = WAKE["prices"](rig, roster, opening, (b, c))
        assert before == {int(h): value for h, value in old["before"].items()}
        arms = {}
        for arm in ARMS:
            plain, record = shoot(rig, opening, arm, False)
            marked, shot = shoot(rig, opening, arm, True)
            for field in ("stock", "credit", "debit", "hand", "sent"):
                np.testing.assert_array_equal(getattr(plain, field), getattr(marked, field))
            assert record["words"] == {
                k: bytes(n & ~(BIT << 3) for n in bytes.fromhex(v)).hex()
                for k, v in shot["words"].items()
            }
            end = WAKE["prices"](rig, roster, plain, (b, c))
            if arm == "ordinary":
                assert record["words"] == old["plain"]["words"]
                assert end == {int(h): value for h, value in old["after"].items()}
            for h in record["words"]:
                roster[h] = LAB["RIG"]["RIG"]["roster"](rig["mesh"], int(h))
            arms[arm] = dict(plain=record, marked=shot, after=end)
        for arm, (_, trigger) in ARMS.items():
            cut = trigger or 1
            for kind in ("plain", "marked"):
                assert arms[arm][kind]["cuts"][cut] == arms["ordinary"][kind]["cuts"][cut]
        rows[name] = dict(before=before, arms=arms)
    return dict(rows=rows, roster=roster, sourceHomes=[b, c])


if __name__ == "__main__":
    cli = argparse.ArgumentParser()
    cli.add_argument("--record", action="store_true")
    args = cli.parse_args()
    if not __debug__:
        raise SystemExit("Enable assertions.")
    data = acquire(14)
    assert data == acquire(18)
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if args.record:
        tmp = path.with_suffix(".tmp")
        tmp.write_bytes(gzip.compress(raw, mtime=0))
        tmp.replace(path)
    assert gzip.decompress(path.read_bytes()) == raw
    print("Both widths reproduce every native paid book and admission cut.")
