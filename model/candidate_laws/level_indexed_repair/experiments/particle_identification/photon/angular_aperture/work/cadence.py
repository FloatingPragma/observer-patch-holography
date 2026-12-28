"""Two pulses from one continuing source, bracketed by an independent pilot."""

from collections import deque
from dataclasses import replace
from functools import cache
import gzip
import json
import random

from acquire import HERE, SOURCE, archive, base, peers, Settlement, words
from sphere202 import distances
from continuation import reserve, advance_reserved


@cache
def layout():
    old = json.load(gzip.open(HERE.parent / "books.json.gz"))
    primary = {int(u) for u in old["books"]["2/1/open"]} - {167}
    pool = {2 * h + l for h in distances(14) for l in (0, 1)}

    def route(start, finish, allowed):
        pred = {start: None}
        todo = deque([start])
        while todo:
            u = todo.popleft()
            if u == finish:
                walk = []
                while u is not None:
                    walk.append(u)
                    u = pred[u]
                return walk[::-1]
            for v in peers(u):
                if v in allowed and v not in pred:
                    pred[v] = u
                    todo.append(v)

    def grow(start, length, allowed, rng):
        # Try simple corridors in a fixed reproducible order. All chosen paths
        # are checked against physical neighbor rosters by the notebook reader.
        for _ in range(1000):
            p = [start]
            while len(p) < length:
                opts = [v for v in peers(p[-1]) if v in allowed and v not in p]
                if not opts:
                    break
                p.append(rng.choice(opts))
            if len(p) == length:
                return p

    second = route(1943, 1601, pool - primary - {167, 1947})
    assert second is not None
    second = [1940, *second, 160]
    remaining = pool - primary - set(second)
    rng = random.Random(26)
    short, long = 8, 20
    pilot_length = len(second) - 1 + (short + long) // 2
    for _ in range(100):
        funding = grow(1947, long, remaining - {167}, rng)
        if funding is None:
            continue
        pilot = grow(167, pilot_length, remaining - set(funding), rng)
        if pilot is not None:
            return dict(
                second=second,
                funding=[1940, *funding],
                pilot=[160, *pilot],
                delays=[short, long],
            )
    raise ValueError("Disjoint pilot and delay corridors unavailable")


def prepare(radius, delay, pilot_on, second_on, first_on, task):
    setting = layout()
    mesh, loc, stock, hand = base(radius, 2, 1)
    stock[loc(160)] = 0
    stock[loc(SOURCE)] += int(first_on)
    second = setting["second"]
    for u, v in zip(second[1:-1], second[2:]):
        hand[loc(u)] = peers(u).index(v)
    for route, n, live in (
        (setting["funding"], delay, second_on),
        (setting["pilot"], len(setting["pilot"]) - 1, pilot_on),
    ):
        path = route[: n + 1][::-1]
        assert path[0] % 2 == SOURCE % 2
        stock[loc(path[0])] += int(live)
        for u, v in zip(path, path[1:]):
            hand[loc(u)] = peers(u).index(v)
    # The first output of 160 goes back to the already-paid 417. Its next
    # side, zero, leads to 320, where the returning surplus can be tracked.
    hand[loc(160)] = peers(160).index(417)
    if task:
        assert not pilot_on
        stock[loc(162)] = 0
        for u, v in ((160, 167), (167, 162), (185, 162)):
            hand[loc(u)] = peers(u).index(v)
    return Settlement(replace(mesh, stock=stock, hand=hand)), loc


def run(radius, delay, pilot_on, second_on, first_on=True, task=False):
    bank, loc = prepare(radius, delay, pilot_on, second_on, first_on, task)
    target = int(first_on) + int(second_on) + int(pilot_on)
    while bank.credit[loc(160)] < target:
        assert bank.progress[0] < 100 and not bank.settled
        bank.advance(limit=1)
    if task:
        bank.advance()
        assert bank.settled and not bank.debit[loc(185)]
        bank = reserve(bank, {loc(185): 1})
        advance_reserved(bank, {loc(185): 1}, limit=1)
        if not bank.debit[loc(185)]:
            bank.advance(limit=1)
        assert bank.debit[loc(185)] == 1
    return words(bank)


def record():
    cases = {}
    for d in layout()["delays"]:
        for label, first, second, pilot, task in [
            ("all", True, True, True, False),
            ("no-pilot", True, True, False, False),
            ("pilot", False, False, True, False),
            ("first", True, False, False, False),
            ("two-task", True, True, False, True),
            ("one-task", True, False, False, True),
        ]:
            key = f"{d}/{label}"
            cases[key] = run(15, d, pilot, second, first, task)
            assert cases[key] == run(16, d, pilot, second, first, task)
    sites = {int(u) for b in cases.values() for u in b}
    return dict(
        layout=layout(), cases=cases, rosters={u: peers(u) for u in sorted(sites)}
    )


if __name__ == "__main__":
    archive(record(), "cadence.json.gz")
    print(
        "Twelve uninterrupted two-pulse, pilot and load exposures reproduced on both collars."
    )
