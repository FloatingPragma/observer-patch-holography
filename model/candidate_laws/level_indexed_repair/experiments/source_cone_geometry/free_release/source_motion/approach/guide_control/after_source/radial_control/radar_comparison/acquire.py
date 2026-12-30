"""Conduct a bilateral fork radar shot with two native waiting reflectors."""

from pathlib import Path
from runpy import run_path
import gzip
import json
import sys

HERE = Path(__file__).resolve().parent
NATIVE = run_path(str(HERE.parent / "acquire.py"))
RIG = run_path(str(HERE.parent / "clocked.py"))["RIG"]
TURNS = 14


def measure(stage, paths, h, landmarks, loc, register, words, clock, *, mirrors=None):
    from continuation import advance_reserved, reserve

    c, p, y, f, o = landmarks
    catch = reserve(stage, [loc(h)])
    advance_reserved(catch, [loc(h)], limit=0)
    while clock(catch, y)[1] == clock(stage, y)[1]:
        assert not catch.settled
        catch.advance(limit=1)
    [issue] = [
        int(n) % 8
        for n in catch.words(loc(y))[sum(clock(stage, y)) :]
        if int(n) % 8 < 3
    ]
    landing = register(y)["doors"][issue]
    assert landing in (f, o)
    RIG["retire"](catch, loc(landing))
    fresh = words(stage, catch)
    catch.advance()
    assert fresh == words(stage, catch)

    def prices(bank):
        records = []
        for site in (25, c):
            offers = []
            for count in range(3):
                pool = [loc(site)] * count
                trial = reserve(bank, pool)
                advance_reserved(trial, pool, limit=0)
                paid = NATIVE["PAY"](trial, loc(site))
                offers.append(words(bank, trial))
                if paid:
                    break
                assert not offers[-1]
            else:
                raise AssertionError("Source assay never cleared.")
            records.append(offers)
        return records

    def prime(bank, site):
        slot = loc(site)
        count = 1 - int(bank.stock[slot])
        assert count in (0, 1)
        result = reserve(bank, [slot] * count)
        advance_reserved(result, [slot] * count)
        assert not words(bank, result)
        return result

    def pay_once(bank, site):
        slot = loc(site)
        run = reserve(bank, [slot])
        advance_reserved(run, [slot], limit=0)
        ticket = NATIVE["PAY"](run, slot)
        assert ticket
        dest = register(site)["doors"][ticket[2] % 8]
        RIG["retire"](run, loc(dest))
        run.advance()
        assert int(run.stock[slot]) == 1
        return run, dest

    ready = catch
    for mirror in (f, o):
        assert y in register(mirror)["doors"]
        ready = prime(ready, mirror)
        for _ in range(3):
            candidate, dest = pay_once(ready, mirror)
            if dest == y:
                break
            ready = candidate
        else:
            raise ValueError("No native door to the calling fork.")
    ready = prime(ready, y)

    def survey(base, dose):
        members = [y, f, o]
        watched = set(members).union(*(register(i)["doors"] for i in members))
        local = {str(i): [int(base.hand[loc(i)]), *clock(base, i)] for i in watched}

        def buy(site):
            pool = [] if site is None else [loc(site)] * dose
            bank = reserve(base, pool)
            advance_reserved(bank, pool)
            assert bank.settled
            return words(base, bank)

        return dict(
            members=members,
            local=local,
            zero=buy(None),
            columns={str(m): buy(m) for m in members},
        )

    drivers = [p]
    if mirrors:
        drivers.extend(mirrors(landmarks, register))
    assert len(drivers) == len(set(drivers)) and not set(drivers) & {y, f, o, c}

    def shoot(base, trigger, closed):
        power = {loc(j): 3 * TURNS + 1 - int(base.stock[loc(j)]) for j in drivers}
        funds = {**power, loc(y): 3}
        run = reserve(base, funds)
        advance_reserved(run, power, limit=0)
        marks = 0
        sent = False
        issued = set()
        replies = set()
        while not run.settled:
            before = {j: sum(clock(run, j)) for j in (p, y, f, o)}
            RIG["advance_clocks"](run, loc, register, clock, drivers)
            for j in (y, f, o):
                for raw in run.words(loc(j))[before[j] :]:
                    op = int(raw) % 8
                    if op >= 3:
                        if j == y and register(y)["incoming"][op - 3] == p:
                            marks += 1
                        continue
                    dest = register(j)["doors"][op]
                    if j == y:
                        assert sent and dest not in issued
                        issued.add(dest)
                        if dest in closed or dest == p:
                            RIG["retire"](run, loc(dest))
                    else:
                        assert dest == y and j not in replies and j not in closed
                        replies.add(j)
                        RIG["retire"](run, loc(y))
            if marks == trigger and not sent:
                advance_reserved(run, {loc(y): 3}, limit=0)
                sent = True
        assert marks == TURNS and issued == {p, f, o}
        assert replies == {f, o} - closed
        fresh = words(base, run)
        return dict(
            prior={s: bytes(base.words(loc(int(s)))).hex() for s in fresh},
            words=fresh,
            closing_bids=prices(run),
        )

    arms = {}
    for turns in range(3):
        arms[turns] = dict(
            preparation=words(catch, ready),
            opening_bids=prices(ready),
            surveys={}
            if mirrors
            else {dose: survey(ready, dose) for dose in (96, 192)},
            shots={
                name: shoot(ready, trigger, closed)
                for name, trigger, closed in (
                    ("both", 2, set()),
                    ("late", 6, set()),
                    ("F", 2, {o}),
                    ("O", 2, {f}),
                    ("shut", 2, {f, o}),
                )
            },
        )
        if turns < 2:
            ready, _ = pay_once(ready, y)
    return dict(
        landmarks=landmarks,
        landing=landing,
        flight=fresh,
        caught_bids=prices(catch),
        arms=arms,
    )


def acquire(width, *, timed=measure):
    data = NATIVE["acquire"](width, 0, timed=timed, timed_after_two=True)
    return dict(
        roster=data["roster"],
        panels={
            f"{mode}/{occ}/{int(key.split('/')[0]) % 10**6}": row["timing"]
            for mode, configurations in data["trials"].items()
            for occ, src in configurations.items()
            for key, row in src["trials"].items()
            if "timing" in row
        },
    )


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Run with assertions. --record creates a missing archive.")
    data = {w: acquire(w) for w in (14, 18)}
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "returns.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as stream:
            stream.write(gzip.compress(raw, mtime=0))
    assert raw == gzip.decompress(path.read_bytes())
    print(
        "Both forks, two reflectors, three outgoing phases and shutter controls reproduce."
    )
