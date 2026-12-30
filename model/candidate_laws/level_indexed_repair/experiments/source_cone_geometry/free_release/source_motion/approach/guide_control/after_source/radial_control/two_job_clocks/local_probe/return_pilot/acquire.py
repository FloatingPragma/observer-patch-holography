"""Compare late calibration receipts after the original near probe has finished."""

import gzip
import json
import sys
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
BASE = run_path(str(HERE.parent / "acquire.py"))
NATIVE = BASE["LAB"]["NATIVE"]
retire = BASE["RIG"]["retire"]


def held(
    stage,
    paths,
    h,
    landmarks,
    loc,
    register,
    words,
    clock,
    pattern=None,
    marks=(14, 15, 16, 17, 18),
    release_mark=3,
):
    from continuation import advance_reserved, reserve

    if h != 15:
        return None
    c, p, y, f, o = landmarks
    near = paths[15]
    (far,) = [path for origin, path in paths.items() if origin % 10**6 == 788132]
    pilots = []
    clocks = {}
    for path, short, landing_clock in ((near, 25, 788063), (far, 788046, 788054)):
        prior, mid, reference = path[-3:]
        (driver,) = [j for j in register(prior)["doors"] if j % 10**6 == short]
        (landing,) = set(register(mid)["doors"]) - {prior, reference}
        clocks[prior] = driver
        clocks[mid] = reference
        (clocks[landing],) = [
            j for j in register(landing)["doors"] if j % 10**6 == landing_clock
        ]
        pilots.extend((driver, reference))
    pilots.append(o)
    stock = {j: int(stage.stock[loc(j)]) for j in pilots}
    idx = (register(o)["doors"].index(y) - int(stage.hand[loc(o)])) % 3

    def bid(bank, buyer):
        offers = []
        for count in range(3):
            q = [loc(buyer)] * count
            trial = reserve(bank, q)
            advance_reserved(trial, q, limit=0)
            paid = NATIVE["PAY"](trial, loc(buyer))
            offers.append(words(bank, trial))
            if paid:
                return offers
            assert not offers[-1]
        raise AssertionError("No price.")

    def exposure(split, echo, mark, extend=()):
        full = {
            loc(j): 3 * (mark + 1 if j == o else 24 if j % 10**6 in extend else 19)
            + 1
            - stock[j]
            for j in pilots
        }
        meter = clocks[o]
        nturn = 27
        if pattern:
            total = sum(pattern[i % len(pattern)] for i in range(nturn))
            full = {
                loc(j): (total if j == o else 3 * nturn) + 1 - stock[j] for j in pilots
            }
        budget = {**full, loc(h): 1, loc(y): 4}
        bank = reserve(stage, budget)
        early = dict(full)
        if split:  # Top up immediately after this marked payment, before its next service opportunity.
            early[loc(o)] = 3 * (mark - 1) + idx + 2 - stock[o]
        if pattern:
            assert not split
            early[loc(o)] = 1 - stock[o]
        advance_reserved(bank, early, limit=0)
        signal_sent = detected = calibration = False
        pm = om = km = 0
        while not bank.settled:
            old = {j: sum(clock(bank, j)) for j in {*pilots, p, y}}
            bank.advance(limit=1)

            def outgoing(j):
                return [
                    register(j)["doors"][w % 8]
                    for w in bank.words(loc(j))[old[j] :]
                    if w % 8 < 3
                ]

            def incoming(j):
                return [
                    register(j)["incoming"][w % 8 - 3]
                    for w in bank.words(loc(j))[old[j] :]
                    if w % 8 >= 3
                ]

            special = False
            for j in pilots:
                for k in outgoing(j):
                    if j == o and k == y:
                        om += 1
                        if om == mark:
                            special = True
                            continue
                    retire(bank, loc(k))
            for k in outgoing(y):
                if not detected:
                    assert signal_sent and not calibration and k in (f, o)
                    detected = True
                else:
                    assert calibration
                retire(bank, loc(k))
            if pattern and meter in incoming(o):
                amount = pattern[km % len(pattern)]
                advance_reserved(bank, [loc(o)] * amount, limit=0)
                km += 1
            pm += incoming(p).count(clocks[p])
            if pm == release_mark and not signal_sent:
                advance_reserved(bank, [loc(h)], limit=0)
                signal_sent = True
            if special:
                assert detected and not calibration
                calibration = True
                # With m payments the last outlet is O. The matched no-mark exposure
                # gets the identical funding and spends exactly m-1 native payments.
                m = (register(y)["doors"].index(o) - int(bank.hand[loc(y)])) % 3 + 1
                paid_grants = m + 1 - int(bank.stock[loc(y)])
                assert 0 <= paid_grants <= 4
                if not echo:
                    retire(bank, loc(y))
                grants = {loc(y): paid_grants}
                if split:
                    grants[loc(o)] = full[loc(o)] - early[loc(o)]
                advance_reserved(bank, grants, limit=0)
        if pattern:
            assert pm == km == nturn and om in (total // 3, (total + 2) // 3)
        else:
            assert pm == (24 if clocks[p] % 10**6 in extend else 19) and om == mark + 1
        assert calibration and detected
        for j, value in stock.items():
            if value == 0:
                retire(bank, loc(j))
            assert int(bank.stock[loc(j)]) == value
        fresh = words(stage, bank)
        return dict(
            words=fresh,
            prior={s: bytes(stage.words(loc(int(s)))).hex() for s in fresh},
            grants=paid_grants,
            opening=[bid(stage, j) for j in (25, c)],
            closing=[bid(bank, j) for j in (25, c)],
        )

    if pattern:
        return dict(
            drivers=pilots,
            clocks=clocks,
            pattern=pattern,
            runs={
                f"{variant}/{mark}": exposure(False, echo, mark)
                for mark in marks
                for variant, echo in (("echo", True), ("withheld", False))
            },
        )
    records = {
        f"{key}/{mark}": exposure(split, echo, mark)
        for mark in (19, 22)
        for key, split, echo in (
            ("split", True, True),
            ("withheld", True, False),
            ("full", False, True),
        )
    }
    for keep in (
        (788054,),
        (788063,),
        (788054, 788063),
        (25, 788054, 788063),
        (25, 788046, 788054, 788063),
    ):
        label = "+".join(map(str, keep))
        for control, split, echo in (
            ("split", True, True),
            ("withheld", True, False),
            ("full", False, True),
        ):
            records[f"{control}/22/{label}"] = exposure(split, echo, 22, keep)
    return dict(drivers=pilots, clocks=clocks, runs=records)


def collect(width, pattern=None, marks=(14, 15, 16, 17, 18), release_mark=3):
    def capture(*args):
        return held(*args, pattern=pattern, marks=marks, release_mark=release_mark)

    native = NATIVE["acquire"](width, 0, timed=capture, timed_after_two=True)
    return dict(
        roster=native["roster"],
        trials={
            mode: {occ: src["trials"]["15/2"]["timing"] for occ, src in sources.items()}
            for mode, sources in native["trials"].items()
        },
    )


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    for filename, pattern, marks in (
        ("books.json.gz", None, ()),
        ("meter.json.gz", (2, 3, 3), (14, 15, 16, 17, 18, 22)),
    ):
        data = {str(w): collect(w, pattern, marks) for w in (14, 18)}
        raw = json.dumps(data, separators=(",", ":"), sort_keys=True).encode()
        file = HERE / filename
        if sys.argv[1:] and not file.exists():
            with file.open("xb") as stream:
                stream.write(gzip.compress(raw, mtime=0))
        assert gzip.decompress(file.read_bytes()) == raw
    print(
        "Split-batch controls and continuously powered returns reproduced on both collars."
    )
