"""Mark a pulse after the source detection at 20 and turn it at an enrolled neighbour."""

import argparse
from dataclasses import replace
import gzip
import json
from pathlib import Path
from runpy import run_path

import numpy as np

HERE = Path(__file__).resolve().parent
PRIORITY = run_path(str(HERE.parents[1] / "priority/acquire.py"))
EXTERIOR, LAB = PRIORITY["EXTERIOR"], PRIORITY["LAB"]
ROSTER = LAB["RIG"]["RIG"]["roster"]
SCIENCE, TURN = 2, 4
PROGRAMS = (
    "ordinary",
    "early113",
    "late113",
    "sham23",
    "reply1",
    "reply2",
    "steer",
    "immediate",
)


def shoot(rig, opening, target, program, marked, chart):
    from continuation import advance_reserved, reserve

    mesh, loc = rig["mesh"], rig["loc"]
    staged = [loc(16)] * 6
    guide = {"early113": (113, 1), "late113": (113, 2), "sham23": (23, 1)}.get(program)
    guide_grant = [loc(guide[0])] if guide else []
    fuel = [loc(20)] * (2 if program in ("steer", "immediate") else 0)
    count = (
        1
        if program == "reply1"
        else 2
        if program in ("reply2", "steer", "immediate")
        else 0
    )
    reply = [loc(target)] * count
    bank = reserve(opening, staged + guide_grant + fuel + reply)
    assert not np.any(bank.mask)
    start = {
        h: int(opening.credit[loc(h)] + opening.debit[loc(h)]) for h in (20, target)
    }
    cuts = {}

    def words(h):
        return bank.words(loc(h))[start[h] :].tolist()

    def trace(h, book):
        return [
            (h, chart[str(h)]["doors"][j])
            if j < 3
            else (chart[str(h)]["incoming"][j - 3], h)
            for value in book
            for j in (value % 8,)
        ]

    advance_reserved(bank, staged, limit=0)
    while True:
        if guide and "guide" not in cuts:
            ticks = int(bank.credit[loc(113)] - opening.credit[loc(113)])
            if ticks == guide[1]:
                cuts["guide"] = ticks
                advance_reserved(bank, guide_grant, limit=0)
        home = words(20)
        away = words(target)
        here, there = trace(20, home), trace(target, away)
        if home and "launch" not in cuts:
            assert here == [(23, 20)]
            cuts["launch"] = len(home)
            if marked:
                bank.mask[loc(20)] |= SCIENCE
            if program == "immediate":
                cuts["fuel"] = len(home)
                advance_reserved(bank, fuel, limit=0)
        if (20, target) in there and "turn" not in cuts:
            cuts["turn"] = len(away)
            # The local cut may include another simultaneous incoming payment.
            # Ensure it is still before the identified reflector's return.
            i = there.index((20, target))
            assert (target, 20) not in there[i + 1 :]
            if marked:
                assert away[i] >> 3 & SCIENCE
                bank.mask[loc(target)] |= TURN
            if reply:
                cuts["reply"] = len(away)
                advance_reserved(bank, reply, limit=0)
        if program == "steer" and "fuel" not in cuts:
            out = next((t for t in here if t[0] == 20), None)
            if out is not None:
                to_target = next(
                    (j for j, t in enumerate(here) if t == (20, target)), None
                )
                returned = (
                    to_target is not None and (target, 20) in here[to_target + 1 :]
                )
                if out[1] != target or returned:
                    cuts["fuel"] = len(home)
                    advance_reserved(bank, fuel, limit=0)
        if bank.settled:
            break
        bank.advance(limit=1)
    assert bank.stock[mesh.sink] == opening.stock[mesh.sink]
    if fuel:
        assert "fuel" in cuts
    if guide:
        assert "guide" in cuts
    booked = (
        6
        + int(bool(guide))
        + (len(fuel) if "fuel" in cuts else 0)
        + (len(reply) if "reply" in cuts else 0)
    )
    assert (
        sum(bank.remaining.values())
        == 6 + len(guide_grant) + len(fuel) + len(reply) - booked
    )
    words_by_home = {
        h: w.hex() for h, w in PRIORITY["FRESH"](opening, bank, mesh).items()
    }
    for h in words_by_home:
        chart[h] = ROSTER(mesh, int(h))
    return bank, dict(words=words_by_home, cuts=cuts, grants=booked)


def acquire(width):
    rig = LAB["RIG"]["prepare"](width)
    from engine import Settlement

    loc, mesh = rig["loc"], rig["mesh"]
    a, b, c = rig["homes"]
    base, _ = rig["source_bank"]([a])
    hand = base.hand.copy()
    for h, turn in ((b, 1), (c, 1), (30, 2)):
        hand[loc(h)] = (int(hand[loc(h)]) + turn) % 3
    base = Settlement(
        replace(base.a, stock=base.stock.copy(), hand=hand, mask=base.mask.copy())
    ).advance()
    chart = {str(h): ROSTER(mesh, h) for h in (20, 23, 115)}
    original = json.loads(gzip.decompress((EXTERIOR / "books.json.gz").read_bytes()))
    prefix = json.loads(
        gzip.decompress((EXTERIOR.parent / "books.json.gz").read_bytes())
    )
    previously = json.loads(
        gzip.decompress((HERE.parents[1] / "priority/books.json.gz").read_bytes())
    )
    rows = {}
    for name, donor, n in (
        ("B3", original["donors"][0], 3),
        ("C3", original["donors"][1], 3),
        ("blank", original["donors"][0], 0),
    ):
        opening, first = LAB["instrument"](rig, chart, set())(base, donor, n, {})
        assert first == prefix["rows"][str(donor)]["budgets"][str(n)]["shots"]["plain"]
        old = original["rows"][str(donor)]["trials"][str(n)]
        before = PRIORITY["WAKE"]["prices"](rig, chart, opening, (b, c))
        assert before == {int(h): v for h, v in old["before"].items()}
        row = {
            "before": before,
            "openingTick20": int(opening.credit[loc(20)]),
            "targets": {},
        }
        for target in (23, 115):
            experiments = {}
            for program in PROGRAMS:
                plain, control = shoot(rig, opening, target, program, False, chart)
                tagged, shot = shoot(rig, opening, target, program, True, chart)
                assert (
                    control["cuts"] == shot["cuts"]
                    and control["grants"] == shot["grants"]
                )
                for field in ("stock", "credit", "debit", "hand", "sent"):
                    np.testing.assert_array_equal(
                        getattr(plain, field), getattr(tagged, field)
                    )
                assert control["words"] == {
                    h: bytes(x % 8 for x in bytes.fromhex(w)).hex()
                    for h, w in shot["words"].items()
                }
                if program == "ordinary":
                    assert control["words"] == old["plain"]["words"]
                prior = {
                    "early113": "at113",
                    "late113": "later113",
                    "sham23": "at23",
                }.get(program)
                if prior and n:
                    assert (
                        control["words"]
                        == previously["rows"][name]["arms"][prior]["plain"]["words"]
                    )
                shot["after"] = PRIORITY["WAKE"]["prices"](rig, chart, plain, (b, c))
                experiments[program] = shot
            row["targets"][target] = experiments
        rows[name] = row
    return dict(rows=rows, sourceHomes=[b, c], roster=chart)


if __name__ == "__main__":
    cli = argparse.ArgumentParser()
    cli.add_argument("--record", action="store_true")
    args = cli.parse_args()
    if not __debug__:
        raise SystemExit("Enable assertions.")
    data = acquire(14)
    assert data == acquire(18)
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    dest = HERE / "books.json.gz"
    if args.record:
        tmp = dest.with_suffix(".tmp")
        tmp.write_bytes(gzip.compress(raw, mtime=0))
        tmp.replace(dest)
    assert gzip.decompress(dest.read_bytes()) == raw
    print("Both collars reproduce all radar shots and their unmarked controls.")
