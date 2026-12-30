"""Let observer 12 initiate and date the ordinary returning pulse."""

import gzip
import json
import sys
from pathlib import Path
from functools import partial
from runpy import run_path

HERE = Path(__file__).resolve().parent
MOUNT = run_path(str(HERE / "acquire.py"))
OPT = MOUNT["OPT"]
RIG = OPT["TIMED"]
TURNS = 23


def orient(bank, ring, loc, reg, words, clock):
    from continuation import reserve, advance_reserved

    for site in [12, 15, *reg(15)["doors"]]:
        reg(site)
    assert 15 not in ring and set(reg(15)["doors"]).isdisjoint(ring)
    for _ in range(3):
        nxt = reserve(bank, [loc(12)])
        advance_reserved(nxt, [loc(12)], limit=0)
        paid = OPT["PAY"](nxt, loc(12))
        assert paid
        target = reg(12)["doors"][paid[2] % 8]
        if target == ring[2]:
            return bank
        OPT["RET"](nxt, loc(target))
        nxt.advance()
        bank = nxt
    raise AssertionError("Receiver 12 has no payable request door to the fork.")


def experiment(
    base,
    active,
    quiet,
    ring,
    drive,
    layers,
    loc,
    reg,
    words,
    clock,
    bids,
    send,
    *,
    late=False,
):
    from continuation import reserve, advance_reserved

    rows = {}
    preparation = {}
    for label, start in (("drive", active), ("quiet", quiet)):
        if late:
            shots = []
            for _ in range(3):
                start, stop, entries = send(start, ring[2], layers[0])
                shots.append([stop, entries])
            preparation[label] = shots
        for launch in (3, 7):
            for enabled in (True, False):
                funds = {loc(15): 3 * TURNS + 1 - int(start.stock[loc(15)])}
                budget = {**funds, loc(12): 1}
                run = reserve(start, budget)
                advance_reserved(run, funds, limit=0)
                marks = 0
                started = False
                hit = False
                while not run.settled:
                    before = clock(run, 15)[1]
                    head = sum(clock(run, 12))
                    RIG["advance_clocks"](run, loc, reg, clock, [15])
                    if clock(run, 15)[1] != before:
                        marks += 1
                    for raw in run.words(loc(12))[head:]:
                        op = int(raw) % 8
                        if op >= 3 and reg(12)["incoming"][op - 3] != 15:
                            assert enabled and started and not hit
                            OPT["RET"](run, loc(12))
                            hit = True
                    if marks == launch and not started:
                        if enabled:
                            advance_reserved(run, [loc(12)], limit=0)
                        started = True
                assert started and marks == TURNS, (label, launch, enabled, marks)
                assert enabled or not hit
                fresh = words(start, run)
                for h in fresh:
                    reg(int(h))
                rows[f"{label}/{launch}/{int(enabled)}"] = dict(
                    prior={h: bytes(start.words(loc(int(h)))).hex() for h in fresh},
                    words=fresh,
                    prices=bids(start),
                )
    result = dict(
        drive=drive,
        drive_prior={h: bytes(base.words(loc(int(h)))).hex() for h in drive},
        rows=rows,
    )
    if late:
        result["preparation"] = preparation
    return result


if __name__ == "__main__":
    if not __debug__ or set(sys.argv[1:]) - {"--record", "--late"}:
        raise SystemExit("Enable assertions; optional --record.")
    late = "--late" in sys.argv
    data = {
        str(w): MOUNT["capture"](
            w, setup=orient, readout=partial(experiment, late=late)
        )
        for w in (14, 18)
    }
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    out = HERE / ("late.json.gz" if late else "echo.json.gz")
    if "--record" in sys.argv:
        with out.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(out.read_bytes()) == raw
    print(
        "Exterior echo reproduced at two local launch times and both levels of collar padding."
    )
