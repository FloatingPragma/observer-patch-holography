"""Follow two free launches from a clocked source to the same fork landing."""

import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
D = HERE.parent
A = run_path(str(D / "acquire.py"))
NATIVE = A["NATIVE"]
retire = A["retire"]
MARKS = A["MARKS"]
TURNS = A["TURNS"]


def measure(stage, paths, origin, landmarks, loc, reg, words, clock):
    from continuation import advance_reserved, reserve

    if origin != 15:
        return
    c, p, y, f, o = landmarks
    near = paths[15]
    (far,) = [path for h, path in paths.items() if h % 10**6 == 788132]
    clocks = {}
    drivers = []
    for path, short, landpilot in ((near, 25, 788063), (far, 788046, 788054)):
        prior, mid, peer = path[-3:]
        (d,) = [s for s in reg(prior)["doors"] if s % 10**6 == short]
        (receiver,) = set(reg(mid)["doors"]) - {prior, peer}
        (rc,) = [s for s in reg(receiver)["doors"] if s % 10**6 == landpilot]
        clocks.update({prior: d, mid: peer, receiver: rc})
        drivers.extend((d, peer))
    drivers.extend((o, 8))
    clocks[15] = 8
    assert clocks[y] == f

    def bid(bank, h):
        result = []
        for n in range(3):
            grants = [loc(h)] * n
            copy = reserve(bank, grants)
            advance_reserved(copy, grants, limit=0)
            outcome = NATIVE["PAY"](copy, loc(h))
            result.append(words(bank, copy))
            if outcome:
                return result
        raise AssertionError("bid")

    runs = {}
    for label, pattern in (("233", (2, 3, 3)), ("222", (2, 2, 2))):
        for control in ("long", "short", "withheld", "reverse"):
            o_supply = sum(pattern[k % 3] for k in range(TURNS))
            stock = {d: int(stage.stock[loc(d)]) for d in drivers}
            funds = {
                loc(d): (o_supply if d == o else 3 * TURNS) + 1 - stock[d]
                for d in drivers
            }
            run = reserve(stage, {**funds, loc(origin): 16, loc(y): 32, loc(p): 16})
            advance_reserved(run, {**funds, loc(o): 1 - stock[o]}, limit=0)
            om = km = pm = fm = 0
            land = []
            costs = []
            paid = {}

            # These scheduled setup jobs are collected at their payees. Neither
            # launch has any such permission on its path.
            def start(u, j):
                assert j <= 3 and u not in paid
                if j:
                    advance_reserved(run, [loc(u)] * j, limit=0)
                    paid[u] = j

            while not run.settled:
                old = {d: sum(clock(run, d)) for d in (*drivers, 15, p, y)}
                run.advance(limit=1)

                def contacts(d, inc):
                    links = reg(d)["incoming" if inc else "doors"]
                    return [
                        links[b % 8 % 3]
                        for b in run.words(loc(d))[old[d] :]
                        if (b % 8 >= 3) == inc
                    ]

                requested = False
                for d in drivers:
                    for dest in contacts(d, False):
                        if d == o and dest == y:
                            om += 1
                            if om in MARKS:
                                requested = True
                                continue
                        retire(run, loc(dest))
                for d in (15, p, y):
                    for dest in contacts(d, False):
                        if d in paid:
                            paid[d] -= 1
                            if paid[d] == 0:
                                del paid[d]
                            retire(run, loc(dest))
                        elif d == y:
                            if len(land) == 0 or (
                                len(land) == 1 and pm >= 41 and pm < 49
                            ):
                                assert dest in (f, o), (label, control, pm, dest)
                                land.append(dest)
                            retire(run, loc(dest))
                if clocks[o] in contacts(o, True):
                    advance_reserved(run, [loc(o)] * pattern[km % 3], limit=0)
                    km += 1
                if clocks[p] in contacts(p, True):
                    pm += 1
                    if pm == 1 and control in ("short", "reverse"):
                        assert reg(15)["doors"][int(run.hand[loc(15)])] == 10
                        start(15, 1)
                    if pm == 3 or (pm == 41 and control != "withheld"):
                        assert not paid
                        advance_reserved(run, [loc(15)], limit=0)
                if f in contacts(y, True):
                    fm += 1
                    # After each crossing of calibration requests at P, fund
                    # P's entire reply turn. Keep both exchanges off the flights.
                    if fm in (11, 149):
                        assert not paid
                        start(y, 3)
                        start(15, 3)
                    if fm == 37:
                        assert len(land) == 1
                        for u, v in (
                            (15, 10 if control == "reverse" else p),
                            (p, y),
                            (y, land[0]),
                        ):
                            n = (reg(u)["doors"].index(v) - int(run.hand[loc(u)])) % 3
                            costs.append(n)
                            start(u, n)
                if (
                    fm in (11, 149)
                    and y in contacts(p, True)
                    and 15 in contacts(p, True)
                ):
                    start(p, 3)
                if requested:
                    assert land and not paid
                    size = (reg(y)["doors"].index(o) - int(run.hand[loc(y)])) % 3 + 1
                    grants = size + 1 - int(run.stock[loc(y)])
                    assert 0 <= grants <= 4
                    advance_reserved(run, [loc(y)] * grants, limit=0)
            assert (pm, fm, km) == (153, 153, 153) and not paid
            assert len(land) == (1 if control == "withheld" else 2)
            assert len(set(land)) == 1
            for u in drivers:
                if stock[u] == 0:
                    retire(run, loc(u))
                assert int(run.stock[loc(u)]) == stock[u]
            fresh = words(stage, run)
            runs[label + "/" + control] = dict(
                words=fresh,
                prior={h: bytes(stage.words(loc(int(h)))).hex() for h in fresh},
                land=land,
                costs=costs,
                bids=[[bid(bank, z) for z in (25, c)] for bank in (stage, run)],
            )
    return dict(members=landmarks, clocks=clocks, drivers=drivers, runs=runs)


def capture(width):
    data = NATIVE["acquire"](width, 0, timed=measure, timed_after_two=True)
    return dict(
        roster=data["roster"],
        trials={
            mode: {occ: r["trials"]["15/2"]["timing"] for occ, r in sources.items()}
            for mode, sources in data["trials"].items()
        },
    )


if __name__ == "__main__":
    assert __debug__ and sys.argv[1:] in ([], ["--record"])
    data = {str(w): capture(w) for w in (14, 18)}
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as stream:
            stream.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print("Replayed the two launches, reversals and controls on both collars.")
