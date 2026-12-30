"""Four causally bracketed replies while both participants' clocks keep running."""

from pathlib import Path
from runpy import run_path
import gzip
import json
import sys
from functools import partial

HERE = Path(__file__).resolve().parent
OLD = run_path(str(HERE.parent / "return_pilot/acquire.py"))
NATIVE = OLD["NATIVE"]
retire = OLD["retire"]
MARKS = (14, 22, 86, 94)
TURNS = 153


def measure(stage, paths, origin, landmarks, loc, reg, words, clock, *, delayed=False):
    from continuation import advance_reserved, reserve

    if origin != 15:
        return None
    c, p, y, f, o = landmarks
    near = paths[15]
    (far,) = [path for h, path in paths.items() if h % 10**6 == 788132]
    drivers = []
    clocks = {}
    for path, short, landpilot in ((near, 25, 788063), (far, 788046, 788054)):
        prior, mid, peer = path[-3:]
        (d,) = [s for s in reg(prior)["doors"] if s % 10**6 == short]
        (receiver,) = set(reg(mid)["doors"]) - {prior, peer}
        (rc,) = [s for s in reg(receiver)["doors"] if s % 10**6 == landpilot]
        clocks.update({prior: d, mid: peer, receiver: rc})
        drivers.extend([d, peer])
    drivers.append(o)
    assert clocks[y] == f

    def bid(bank, h):
        attempts = []
        for n in range(3):
            grants = [loc(h)] * n
            copy = reserve(bank, grants)
            advance_reserved(copy, grants, limit=0)
            result = NATIVE["PAY"](copy, loc(h))
            attempts.append(words(bank, copy))
            assert bool(result) == bool(attempts[-1])
            if result:
                return attempts
        raise AssertionError("No bid")

    runs = {}
    for label, pattern in (("233", (2, 3, 3)), ("222", (2, 2, 2))):
        o_supply = sum(pattern[k % 3] for k in range(TURNS))
        for control in ("late86",) if delayed else ("full", "stop86"):
            stock = {d: int(stage.stock[loc(d)]) for d in drivers}
            funds = {
                loc(d): (o_supply if d == o else 3 * TURNS) + 1 - stock[d]
                for d in drivers
            }
            run = reserve(stage, {**funds, loc(origin): 1, loc(y): 4 * len(MARKS)})
            advance_reserved(run, {**funds, loc(o): 1 - stock[o]}, limit=0)
            om = km = pm = fm = 0
            waiting = None
            sent = False
            landed = None
            jobs = []
            while not run.settled:
                old = {d: sum(clock(run, d)) for d in {*drivers, p, y}}
                run.advance(limit=1)

                def contacts(home, incoming):
                    links = reg(home)["incoming" if incoming else "doors"]
                    return [
                        links[b % 8 % 3]
                        for b in run.words(loc(home))[old[home] :]
                        if (b % 8 >= 3) == incoming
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
                for dest in contacts(y, False):
                    if landed is None:
                        assert sent and not jobs and dest in (f, o)
                        landed = dest
                    else:
                        assert jobs
                    retire(run, loc(dest))
                if clocks[o] in contacts(o, True):
                    advance_reserved(run, [loc(o)] * pattern[km % 3], limit=0)
                    km += 1
                pm += contacts(p, True).count(clocks[p])
                if pm == 3 and not sent:
                    advance_reserved(run, [loc(origin)], limit=0)
                    sent = True
                fm += contacts(y, True).count(f)
                if waiting is not None and fm >= waiting[0]:
                    assert fm == waiting[0]
                    advance_reserved(run, [loc(y)] * waiting[1], limit=0)
                    waiting = None
                if requested:
                    assert landed is not None and not (jobs and jobs[-1][0] >= om)
                    size = (
                        (reg(y)["doors"].index(o) - int(run.hand[loc(y)])) % 3 + 1
                        if not jobs
                        else 3
                    )
                    grants = size + 1 - int(run.stock[loc(y)])
                    assert 0 <= grants <= 4
                    jobs.append((om, grants))
                    if control == "stop86" and om == 86:
                        retire(run, loc(y))
                    if control == "late86" and om == 86:
                        assert waiting is None and grants == 2
                        waiting = (fm + 5, grants)
                    else:
                        advance_reserved(run, [loc(y)] * grants, limit=0)
            assert waiting is None and fm == TURNS
            assert [q for q, n in jobs] == list(MARKS) and pm == km == TURNS
            for d in drivers:
                if stock[d] == 0:
                    retire(run, loc(d))
                assert int(run.stock[loc(d)]) == stock[d]
            fresh = words(stage, run)
            runs[f"{label}/{control}"] = dict(
                words=fresh,
                prior={h: bytes(stage.words(loc(int(h)))).hex() for h in fresh},
                landed=landed,
                bids=[[bid(bank, z) for z in (25, c)] for bank in (stage, run)],
                jobs=jobs,
            )
    return dict(members=landmarks, clocks=clocks, drivers=drivers, runs=runs)


def capture(width, delayed=False):
    data = NATIVE["acquire"](
        width, 0, timed=partial(measure, delayed=delayed), timed_after_two=True
    )
    return dict(
        roster=data["roster"],
        trials={
            mode: {
                occupied: r["trials"]["15/2"]["timing"]
                for occupied, r in sources.items()
            }
            for mode, sources in data["trials"].items()
        },
    )


if __name__ == "__main__":
    args = set(sys.argv[1:])
    if not __debug__ or args - {"--record", "--late"}:
        raise SystemExit("Enable assertions.")
    data = {w: capture(w, delayed="--late" in args) for w in (14, 18)}
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    file = HERE / ("late.json.gz" if "--late" in args else "books.json.gz")
    if "--record" in args:
        with file.open("xb") as stream:
            stream.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(file.read_bytes()) == raw
    print(
        "Recovered four bracketed requests through 153 local pilot turns on both collars."
    )
