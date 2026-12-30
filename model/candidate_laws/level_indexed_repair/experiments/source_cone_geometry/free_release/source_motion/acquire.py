"""Unassisted single-surplus launches and independent source and ruler purchases."""

from dataclasses import replace
from pathlib import Path
from runpy import run_path
import gzip
import json
import sys

HERE = Path(__file__).resolve().parent
R = run_path(str(HERE / "read.py"))
S = run_path(str(R["SOURCE"] / "acquire.py"))
OLD = S["OLD"]


def capture(width):
    rig = OLD["LAB"]["RIG"]["prepare"](width)
    from continuation import advance_reserved, reserve
    from engine import Settlement

    mesh, loc = rig["mesh"], rig["loc"]
    a, b, c = rig["homes"]
    base, _ = rig["source_bank"]([a])
    hand = base.hand.copy()
    for site, shift in ((b, 1), (c, 1), (30, 2)):
        index = loc(site)
        hand[index] = (int(hand[index]) + shift) % 3
    base = Settlement(
        replace(base.a, stock=base.stock.copy(), hand=hand, mask=base.mask.copy())
    ).advance()
    chart = {}

    def register(h):
        if str(h) not in chart:
            chart[str(h)] = S["RADAR"]["ROSTER"](mesh, h)
        return chart[str(h)]

    def words(before, after):
        fresh = S["RADAR"]["PRIORITY"]["FRESH"](before, after, mesh)
        for h in fresh:
            register(int(h))
        return {str(h): v.hex() for h, v in fresh.items()}

    def issue(bank, h, n):
        grant = [loc(h)] * n
        out = reserve(bank, grant)
        advance_reserved(out, grant)
        assert out.settled and not out.remaining
        return out

    def buy(bank, h):
        offers = []
        for n in range(3):
            grants = [loc(h)] * n
            copy = reserve(bank, grants)
            advance_reserved(copy, grants, limit=0)
            purchase = OLD["WORK"](copy, loc(h))
            offers.append(words(bank, copy))
            if purchase is not None:
                return offers
            assert not offers[-1]
        raise AssertionError("No witnessed payment")

    archived = R["load"](R["SOURCE"] / "books.json.gz")[str(width)]
    homes = set(map(int, archived["trials"]["C3"]["formation"]))
    launchers = sorted(
        (
            {20, 23}
            | homes
            | {v for h in homes for v in register(h)["doors"] if v is not None}
        )
        - {b, c}
    )
    box = {"sources": [b, c], "arms": {}, "roster": chart}
    quiet = None
    for arm in R["ARMS"]:
        label = "C3" if arm == "C3" else "blank"
        donor = S["ORIGINAL"]["rows"][label]["donor"]
        funds = [loc(donor)] * (3 if arm == "C3" else 0)
        start = reserve(base, funds)
        start.mask[loc(donor)] = 1
        for h in (b, c):
            start.mask[loc(h)] = 2
        for h in S["ORIGINAL"]["guards"]:
            start.mask[loc(h)] |= 4
        advance_reserved(start, funds)
        if arm == "direct":
            start = issue(start, c, 1)
        assert start.settled
        formation = words(base, start)
        assert formation == archived["trials"][arm]["formation"]
        if arm == "blank":
            quiet = start
        row = {
            "formation": formation,
            "bids": [buy(start, h) for h in (b, c)],
            "shots": {},
        }
        for h in launchers:
            register(h)
            stop = issue(start, h, 1)
            shot = {
                "bid": buy(start, h),
                "words": words(start, stop),
                "loss": int(
                    stop.debit.sum()
                    - start.debit.sum()
                    - stop.credit.sum()
                    + start.credit.sum()
                ),
                "bids": [buy(stop, s) for s in (b, c)],
            }
            row["shots"][str(h)] = shot
        box["arms"][arm] = row
    _, buyers = R["compare"](box)
    watched = sorted(
        set(buyers) | {v for h in buyers for v in register(h)["doors"] if v is not None}
    )
    assert quiet is not None
    for h in watched:
        register(h)
    meter = {
        str(h): [
            int(quiet.hand[loc(h)]),
            int(quiet.credit[loc(h)]),
            int(quiet.debit[loc(h)]),
        ]
        for h in watched
    }
    columns = {}
    for h in buyers:
        work = words(quiet, issue(quiet, h, 96))
        columns[str(h)] = {str(w): work.get(str(w), "") for w in watched}
    box["survey"] = {
        "local": meter,
        "blank": {str(h): "" for h in watched},
        "columns": {"96": columns},
    }
    print(
        f"Width {width}: {len(launchers)} launchers, 3 free preparations each, {len(buyers)} ruler buyers.",
        flush=True,
    )
    return box


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. Use --record only for a missing archive.")
    data = {str(w): capture(w) for w in (14, 18)}
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    file = HERE / "books.json.gz"
    if sys.argv[1:]:
        with file.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(file.read_bytes()) == raw
