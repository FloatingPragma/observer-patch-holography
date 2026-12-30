"""Release one stock packet at 15 after the fork's second two-way reply."""

import gzip
import json
import sys
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
BASE = run_path(str(HERE.parent / "acquire.py"))
NATIVE = BASE["NATIVE"]
retire = BASE["retire"]
MARKS = BASE["MARKS"]
TURNS = BASE["TURNS"]


def trial(stage, paths, h, landmarks, loc, reg, words, clock, *, control):
    from continuation import reserve, advance_reserved

    if h != 15:
        return None
    c, p, y, f, o = landmarks
    donors = {}
    motors = []
    (far,) = [path for j, path in paths.items() if j % 10**6 == 788132]
    for path, a, b in ((paths[15], 25, 788063), (far, 788046, 788054)):
        tx, mid, peer = path[-3:]
        (meter,) = [q for q in reg(tx)["doors"] if q % 10**6 == a]
        (dest,) = set(reg(mid)["doors"]) - {tx, peer}
        (k,) = [q for q in reg(dest)["doors"] if q % 10**6 == b]
        donors.update({tx: meter, mid: peer, dest: k})
        motors.extend([meter, peer])
    motors.append(o)
    mset = set(motors)
    interior = {h, *reg(h)["doors"]}
    assert interior == {8, 10, 12, 15} and not mset & interior
    sinks = {v for u in interior for v in reg(u)["doors"]} - interior
    read = mset | interior | {y}
    ks = donors[o]

    def outgoing(run, old, j):
        return [
            reg(j)["doors"][z % 8] for z in run.words(loc(j))[old[j] :] if z % 8 < 3
        ]

    def incoming(run, old, j):
        return [
            reg(j)["incoming"][z % 8 - 3]
            for z in run.words(loc(j))[old[j] :]
            if z % 8 >= 3
        ]

    results = {}
    openings = {}
    absorb_return = control == "absorb"
    for label, pattern in (("233", (2, 3, 3)), ("222", (2, 2, 2))):
        stocks = {j: int(stage.stock[loc(j)]) for j in motors}
        funds = {
            loc(j): (sum(pattern[k % 3] for k in range(TURNS)) if j == o else 3 * TURNS)
            + 1
            - stocks[j]
            for j in motors
        }
        initial = reserve(stage, {**funds, loc(h): 1, loc(y): 16})
        advance_reserved(initial, {**funds, loc(o): 1 - stocks[o]}, limit=0)
        om = km = pm = 0
        opened = False
        caught = False
        while not opened:
            before = {j: sum(clock(initial, j)) for j in read}
            initial.advance(limit=1)
            req = False
            for j in motors:
                for v in outgoing(initial, before, j):
                    if j == o and v == y:
                        om += 1
                        if om in MARKS:
                            req = True
                            continue
                    retire(initial, loc(v))
            for v in outgoing(initial, before, y):
                if not caught:
                    assert pm >= 3 and om < MARKS[0] and v in (f, o)
                    caught = True
                elif om == 22 and v == o:
                    opened = True
                retire(initial, loc(v))
            if ks in incoming(initial, before, o):
                advance_reserved(initial, [loc(o)] * pattern[km % 3], limit=0)
                km += 1
            last = pm
            pm += incoming(initial, before, p).count(donors[p])
            if last < 3 <= pm:
                advance_reserved(initial, [loc(h)], limit=0)
            if req:
                assert caught and om in (14, 22)
                size = (reg(y)["doors"].index(o) - int(initial.hand[loc(y)])) % 3 + 1
                advance_reserved(
                    initial, [loc(y)] * (size + 1 - int(initial.stock[loc(y)])), limit=0
                )
        assert int(initial.stock[loc(y)]) == 1
        initialwords = words(stage, initial)
        openings[label] = dict(
            words=initialwords,
            prior={q: bytes(stage.words(loc(int(q)))).hex() for q in initialwords},
        )
        designs = (
            ((48, False, False), (48, True, True), (96, False, False), (96, True, True))
            if absorb_return
            else (
                (0, True, True),
                (48, False, False),
                (48, True, False),
                (48, True, True),
                (96, False, False),
                (96, True, True),
            )
        )
        if control == "small":
            designs = ((6, False, False), (42, False, False), (42, True, True))
        if control == "remote":
            designs = tuple((n, live, live) for n in (24, 72) for live in (False, True))
        for dose, power, report in designs:
            source = 8 if control == "remote" and dose == 72 else h
            run = reserve(initial, {loc(source): dose, loc(y): 2 * dose})
            advance_reserved(run, [loc(source)] * dose, limit=0)
            if not power:
                for j in motors:
                    while run.stock[loc(j)] > 1:
                        retire(run, loc(j))
            sent = om
            turn = km
            while not run.settled:
                before = {j: sum(clock(run, j)) for j in read}
                run.advance(limit=1)
                req = False
                for j in motors:
                    for v in outgoing(run, before, j):
                        assert power
                        if j == o and v == y:
                            sent += 1
                            if sent in MARKS:
                                req = True
                                continue
                        retire(run, loc(v))
                for j in interior:
                    for v in outgoing(run, before, j):
                        if (v in sinks and v != y) or (absorb_return and v == h):
                            retire(run, loc(v))
                hits = incoming(run, before, y).count(p)
                if hits:
                    assert hits == 1
                    if report:
                        advance_reserved(run, [loc(y)] * 2, limit=0)
                    else:
                        retire(run, loc(y))
                for v in outgoing(run, before, y):
                    retire(run, loc(v))
                if ks in incoming(run, before, o):
                    assert power
                    advance_reserved(run, [loc(o)] * pattern[turn % 3], limit=0)
                    turn += 1
                if req:
                    assert not hits and sent in (86, 94)
                    size = (reg(y)["doors"].index(o) - int(run.hand[loc(y)])) % 3 + 1
                    advance_reserved(
                        run, [loc(y)] * (size + 1 - int(run.stock[loc(y)])), limit=0
                    )
            fresh = words(initial, run)
            tag = f"{label}/{dose}/" + (
                "report" if report else "passive" if power else "dark"
            )
            results[tag] = dict(
                words=fresh,
                prior={q: bytes(initial.words(loc(int(q)))).hex() for q in fresh},
            )
    return dict(
        members=landmarks, drivers=motors, clocks=donors, opening=openings, runs=results
    )


def capture(width, control):
    from functools import partial

    n = NATIVE["acquire"](
        width, 0, timed=partial(trial, control=control), timed_after_two=True
    )
    return dict(
        roster=n["roster"],
        trials={
            g: {s: v["trials"]["15/2"]["timing"] for s, v in data.items()}
            for g, data in n["trials"].items()
        },
    )


if __name__ == "__main__":
    if not __debug__ or set(sys.argv[1:]) - {
        "--record",
        "--absorb",
        "--small",
        "--remote",
    }:
        raise SystemExit("Enable assertions.")
    options = [x for x in ("absorb", "small", "remote") if "--" + x in sys.argv]
    assert len(options) <= 1
    control = options[0] if options else "usual"
    raw = json.dumps(
        {str(w): capture(w, control) for w in (14, 18)},
        sort_keys=True,
        separators=(",", ":"),
    ).encode()
    dest = (
        HERE
        / {
            "absorb": "absorbed.json.gz",
            "small": "small.json.gz",
            "remote": "remote.json.gz",
            "usual": "books.json.gz",
        }[control]
    )
    if "--record" in sys.argv:
        with dest.open("xb") as out:
            out.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(dest.read_bytes()) == raw
    print(
        "Single deposits reproduce along with two-way clock commissioning on both collars."
    )
