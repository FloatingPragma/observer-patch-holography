"""Install a fifth motor at the near receiving fork's alternate landing."""

from pathlib import Path
from runpy import run_path
import gzip
import json
import sys

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE.parent / "acquire.py"))["RIG"]
RIG = LAB["RIG"]


def measure(stage, paths, h, landmarks, loc, register, words, clock):
    from continuation import reserve, advance_reserved

    if h != 15:
        return None
    c, p, y, f, o = landmarks

    def bids(bank):
        prices = []
        for buyer in (25, c):
            offers = []
            for n in range(3):
                funds = [loc(buyer)] * n
                trial = reserve(bank, funds)
                advance_reserved(trial, funds, limit=0)
                paid = LAB["NATIVE"]["PAY"](trial, loc(buyer))
                offers.append(words(bank, trial))
                if paid:
                    break
                assert not offers[-1]
            else:
                raise AssertionError("Source bid did not clear.")
            prices.append(offers)
        return prices

    assert o % 10**6 == 788060
    starts = {int(k) % 10**6: int(k) for k in paths}
    clock_sites = {}
    pilots = []
    for emitter, driver_suffix in ((15, 25), (788132, 788046)):
        prior, mid, reference = paths[starts[emitter]][-3:]
        (driver,) = [v for v in register(prior)["doors"] if v % 10**6 == driver_suffix]
        pilots.extend([driver, reference])
        (other,) = set(register(mid)["doors"]) - {prior, reference}
        clock_sites[prior] = driver
        clock_sites[mid] = reference
        other_clock = 788063 if emitter == 15 else 788054
        (clock_sites[other],) = [
            v for v in register(other)["doors"] if v % 10**6 == other_clock
        ]
    assert o in clock_sites and y in register(o)["doors"]
    pilots.append(o)
    stock = {j: int(stage.stock[loc(j)]) for j in pilots}
    funding = {loc(j): 3 * 19 + 1 - stock[j] for j in pilots}
    run = reserve(stage, {**funding, loc(h): 1})
    advance_reserved(run, funding, limit=0)
    count = 0
    sent = arrived = False
    while not run.settled:
        before_p = sum(clock(run, p))
        before_y = sum(clock(run, y))
        RIG["advance_clocks"](run, loc, register, clock, pilots)
        for raw in run.words(loc(p))[before_p:]:
            op = int(raw) % 8
            if op >= 3 and register(p)["incoming"][op - 3] == clock_sites[p]:
                count += 1
        for raw in run.words(loc(y))[before_y:]:
            op = int(raw) % 8
            if op < 3:
                assert sent and not arrived
                recv = register(y)["doors"][op]
                assert recv in (f, o)
                RIG["retire"](run, loc(recv))
                arrived = True
        if count == 3 and not sent:
            advance_reserved(run, [loc(h)], limit=0)
            sent = True
    assert count == 19 and sent and arrived
    for j, n in stock.items():
        if not n:
            RIG["retire"](run, loc(j))
        assert int(run.stock[loc(j)]) == n
    opening, closing = bids(stage), bids(run)
    assert [len(x) for x in opening] == [len(x) for x in closing]
    fresh = words(stage, run)
    return dict(
        prior={s: bytes(stage.words(loc(int(s)))).hex() for s in fresh},
        words=fresh,
        drivers=pilots,
        clocks=clock_sites,
        opening_bids=opening,
        closing_bids=closing,
    )


def acquire(width):
    data = LAB["NATIVE"]["acquire"](width, 0, timed=measure, timed_after_two=True)
    return {
        "roster": data["roster"],
        "trials": {
            mode: {
                occ: source["trials"]["15/2"]["timing"] for occ, source in arms.items()
            }
            for mode, arms in data["trials"].items()
        },
    }


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. Use --record to create a missing archive.")
    data = {w: acquire(w) for w in (14, 18)}
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert raw == gzip.decompress(path.read_bytes())
    print("Reproduced fifth motor on both source holdings and guides on both collars.")
