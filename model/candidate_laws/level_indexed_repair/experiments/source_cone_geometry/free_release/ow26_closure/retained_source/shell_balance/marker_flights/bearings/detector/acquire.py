"""Shoot independent angular pilots, one-job test probes and centre radar on the same opening."""

import argparse
from dataclasses import replace
import gzip
import json
from pathlib import Path
from runpy import run_path


HERE = Path(__file__).resolve().parent
SHELL = HERE.parents[2]
EXTERIOR = SHELL / "wake/reporter/prepaid/exterior"
WAKE = run_path(str(EXTERIOR / "check.py"))["LAB"]
LAB = WAKE["LAB"]
ROSTER = LAB["RIG"]["RIG"]["roster"]
FRESH = run_path(str(EXTERIOR / "stationary/circuit/acquire.py"))["fresh_words"]


def calibration_radar(rig, bank, target, reply, roster, marked):
    from continuation import reserve, advance_reserved

    mesh, loc = rig["mesh"], rig["loc"]
    centre = 2
    launch = [loc(centre)] * 4
    supplement = [loc(target)] * reply
    end = reserve(bank, launch + supplement)
    if marked:
        end.mask[loc(centre)] |= 8
    advance_reserved(end, launch, limit=0)
    cut = None
    site = loc(target)
    start = int(bank.credit[site] + bank.debit[site])
    while True:
        if cut is None:
            journal = end.words(site)[start:]
            if any(
                (word % 8) >= 3
                and roster[str(target)]["incoming"][word % 8 - 3] == centre
                for word in map(int, journal)
            ):
                cut = len(journal)
                if marked:
                    end.mask[site] |= 16
                advance_reserved(end, supplement, limit=0)
        if end.settled:
            break
        end.advance(limit=1)
    assert (
        cut is not None
        and not end.remaining
        and end.stock[mesh.sink] == bank.stock[mesh.sink]
    )
    words = FRESH(bank, end, mesh)
    for h in words:
        roster[h] = ROSTER(mesh, int(h))
    return dict(words={h: v.hex() for h, v in words.items()}, cut=cut)


def acquire(width):
    rig = LAB["RIG"]["prepare"](width)
    from engine import Settlement

    mesh, loc = rig["mesh"], rig["loc"]
    a, b, c = rig["homes"]
    base, _ = rig["source_bank"]([a])
    hand = base.hand.copy()
    for home, delta in ((b, 1), (c, 1), (30, 2)):
        hand[loc(home)] = (int(hand[loc(home)]) + delta) % 3
    base = Settlement(
        replace(base.a, stock=base.stock.copy(), hand=hand, mask=base.mask.copy())
    ).advance()
    pre = json.loads(gzip.decompress((EXTERIOR.parent / "books.json.gz").read_bytes()))
    roster = {str(h): ROSTER(mesh, h) for h in (2, b, c)}
    collectors = set()
    shoot = LAB["instrument"](rig, roster, collectors)
    rows = {}
    for name, donor, amount in (
        ("B3", pre["donors"][0], 3),
        ("C3", pre["donors"][1], 3),
        ("blank", pre["donors"][0], 0),
    ):
        setup, original = shoot(base, donor, amount, {})
        assert (
            original
            == pre["rows"][str(donor)]["budgets"][str(amount)]["shots"]["plain"]
        )
        row = dict(
            before=WAKE["prices"](rig, roster, setup, (b, c)),
            starts={h: int(setup.credit[loc(h)]) for h in (2, b, c)},
            pilots={},
            trials={},
            radar={},
        )
        for neighbour in sorted(
            set(roster[str(b)]["incoming"] + roster[str(c)]["incoming"])
        ):
            _, pilot = shoot(setup, neighbour, 4, {neighbour: 16})
            row["pilots"][neighbour] = pilot
        for guide in (None, 23, 115):
            opened, control = shoot(setup, guide or 20, int(guide is not None), {})
            phase = dict(
                guide=control,
                before=WAKE["prices"](rig, roster, opened, (b, c)),
                probes={},
            )
            for home in (20, 29):
                plain, record = shoot(opened, home, 1, {})
                _, marked = shoot(opened, home, 1, {home: 16, b: 2, c: 4})
                assert record["loss"] == marked["loss"] == 0
                assert record["words"] == {
                    h: bytes(z % 8 for z in bytes.fromhex(ws)).hex()
                    for h, ws in marked["words"].items()
                }
                phase["probes"][home] = dict(
                    signal=marked, after=WAKE["prices"](rig, roster, plain, (b, c))
                )
            row["trials"][str(guide)] = phase
        for h in (b, c):
            row["radar"][h] = {}
            for n in (0, 2, 3):
                marked = calibration_radar(rig, setup, h, n, roster, True)
                plain = calibration_radar(rig, setup, h, n, roster, False)
                assert plain["cut"] == marked["cut"]
                assert plain["words"] == {
                    k: bytes(z % 8 for z in bytes.fromhex(v)).hex()
                    for k, v in marked["words"].items()
                }
                row["radar"][h][n] = marked
        rows[name] = row
    assert not collectors
    return dict(rows=rows, homes=[b, c], roster=roster)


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
    print(
        "Both Level 202 collars agree on the independent pilot, science, guide and radar acquisitions."
    )
