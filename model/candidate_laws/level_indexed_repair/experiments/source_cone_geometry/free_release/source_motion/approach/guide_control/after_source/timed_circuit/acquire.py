"""Run an independent observer clock through the original source circuit and bypass."""

import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
GUIDE = run_path(str(HERE.parent / "acquire.py"))
TURNS = 14


def retire(run, slot):
    assert run.stock[slot] >= 1
    run.stock[slot] -= 1
    run.stock[run.a.sink] += 1


def advance_clocks(run, loc, register, clock, drivers):
    """Advance all sites normally and retire each motor payment upon delivery."""
    previous = [clock(run, h)[1] for h in drivers]
    run.advance(limit=1)
    for h, old in zip(drivers, previous, strict=True):
        spent = clock(run, h)[1] - old
        if spent:
            assert spent == 3
            for tap in register(h)["doors"]:
                retire(run, loc(tap))


def instrument(start, ring, loc, register, words, clock, bids):
    from continuation import advance_reserved, reserve

    c, r = ring[:2]
    clocks = sorted(set(register(c)["doors"]) - set(ring))
    assert len(clocks) == 2
    panel = {}
    for driver in clocks:
        motor, home = loc(driver), loc(c)
        assert c in register(driver)["doors"] and driver not in ring
        for trigger in (2, 6):
            for arm in ("occupied", "vacant", "withheld"):
                blank = reserve(start, [])
                if arm == "vacant":
                    blank.stock[home] -= 1
                    blank.stock[blank.a.sink] += 1
                before = bids(blank)
                power = 3 * TURNS + 1 - int(blank.stock[motor])
                run = reserve(blank, {motor: power, home: 1})
                advance_reserved(run, {motor: power}, limit=0)
                marks = 0
                driven = returned = False

                while not run.settled:
                    cursor = sum(clock(run, c))
                    advance_clocks(run, loc, register, clock, [driver])
                    incoming = register(c)["incoming"]
                    for raw in run.words(home)[cursor:]:
                        op = int(raw) % 8
                        if op < 3:
                            continue
                        peer = incoming[op - 3]
                        if peer == driver:
                            marks += 1
                        else:
                            assert driven and not returned and peer == r
                            retire(run, home)
                            returned = True
                    if marks == trigger and arm != "withheld" and not driven:
                        run.mask[home] |= 8
                        advance_reserved(run, [home], limit=0)
                        driven = True
                if arm == "vacant":
                    retire(run, home)
                assert marks == TURNS and returned == (arm == "occupied")
                assert int(run.stock[home]) == int(blank.stock[home])
                assert int(run.stock.sum()) + run.remaining.total() == int(
                    run.a.stock.sum()
                )
                fresh = words(blank, run)
                panel[f"{driver}/{trigger}/{arm}"] = {
                    "prior": {h: bytes(blank.words(loc(int(h)))).hex() for h in fresh},
                    "words": fresh,
                    "opening_bids": before,
                    "closing_bids": bids(run),
                }
    return panel


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    data = {w: GUIDE["capture"](w, False, prepared=instrument) for w in (14, 18)}
    raw = json.dumps(data, separators=(",", ":"), sort_keys=True).encode()
    out = HERE / "books.json.gz"
    if sys.argv[1:]:
        with out.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(out.read_bytes()) == raw
    print("Paid clocks, source pulses and controls reproduced at both widths.")
