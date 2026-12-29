"""Trigger opposed source batches on a held catcher's first real paid motor receipt."""

from dataclasses import replace
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
STATIC = HERE.parents[1]
PAID = run_path(str(HERE.parent / "paid_modes/acquire.py"))
BASE = run_path(str(STATIC / "small.py"))
API, SMALL = BASE["API"], BASE["SMALL"]
S, SERVICE = PAID["S"], PAID["SERVICE"]
COUNT = 160


def acquire(level, width=4):
    archive = json.load(
        gzip.open(STATIC / ("small.json.gz" if level == 1 else "books.json.gz"))
    )
    if level == 1:
        mesh = SMALL["prepare"](1, placement=1, stock=1)
        mesh = replace(mesh, mask=np.zeros_like(mesh.mask))
        ids = {u: u for u in range(mesh.sink)}
    else:
        mesh, ids, _ = API["LAB"]["apparatus"](width)
    sites = archive["sites"]
    ring = [ids[u] for u in sites[:6]]
    catcher, motor = ids[sites[6]], ids[sites[12]]
    assert catcher in mesh.near[motor] and set(mesh.near[motor]).isdisjoint(ring)
    index = {u: s for s, u in ids.items()}
    roster = [*sites]
    for u in mesh.near[motor]:
        v = index[int(u)]
        if v not in roster:
            roster.append(v)
    loc = [ids[u] for u in roster]
    order = {u: i for i, u in enumerate(loc)}
    chart = {
        i: [
            [order.get(int(v)) for v in mesh.near[u]],
            [order.get(int(v)) for v in mesh.priority[u] if v >= 0],
        ]
        for i, u in enumerate(loc)
    }
    stock = np.zeros_like(mesh.stock)
    stock[[ids[u] for u in sites]] = 1
    hand = np.zeros_like(mesh.hand)
    hand[loc[:12]] = archive["initial"]
    cold = S.Settlement(replace(mesh, stock=stock, hand=hand)).advance()
    cases = {}
    admissions = {}
    at_twelve = {}
    clock_door = list(mesh.near[motor]).index(catcher)
    for schedule in ("off", "first", "last", "reverse", "divided"):
        scan = ring[::-1] if schedule == "reverse" else ring
        cap = 1 if schedule == "divided" else 3
        arms = list(PAID["program"]())
        if schedule in ("off", "first"):
            arms.extend(
                ("double/" + name, [2 * v for v in grants])
                for name, grants in PAID["program"]()
                if name != "blank"
            )
        for name, grants in arms:
            totals = dict(zip(ring, grants, strict=True))
            dose = 0 if schedule == "off" else 3 * COUNT
            budget = totals | {motor: dose}
            b = S.reserve(cold, budget)
            if dose:
                S.advance_reserved(b, {motor: dose}, limit=0)
                while not b.credit[catcher]:
                    assert SERVICE["mounted"](b, [motor] * cap) == 0
                assert b.credit[catcher] == 1 and b.debit[catcher] == 0
            admissions[f"{schedule}/{name}"] = [
                int(b.credit[catcher]),
                int(b.debit[motor]),
                grants,
            ]
            assert not (b.debit[ring] + b.credit[ring]).any()
            S.advance_reserved(b, totals, limit=0)
            for _ in range(4 * COUNT + 1):
                science = [u for u in scan for _ in range(min(3, int(b.stock[u]) - 1))]
                clock = [motor] * min(cap, int(b.stock[motor]) - 1)
                if not science and not clock:
                    break
                if not clock and science and dose:
                    raise AssertionError(
                        "The independent clock budget was exhausted before collection"
                    )
                batches = (
                    (science, clock)
                    if schedule in ("reverse", "last")
                    else (clock, science)
                )
                for tasks in batches:
                    if tasks:
                        assert SERVICE["mounted"](b, tasks) == 0
                    if (
                        tasks is clock
                        and schedule == "first"
                        and b.sent[motor, clock_door] == 12
                    ):
                        at_twelve[f"{schedule}/{name}"] = [
                            b.words(i).tobytes().hex() for i in ring
                        ]
            assert not b.remaining and not b.stock[mesh.sink]
            assert np.all(b.stock[ring] == 1) and b.stock[motor] == 1
            assert b.debit[motor] == dose and b.debit[catcher] == 0
            assert all(int(b.sent[motor, k]) == dose // 3 for k in range(3))
            assert int(b.credit[catcher]) == dose // 3 + int(
                b.sent[ring[0], list(mesh.near[ring[0]]).index(catcher)]
            )
            pages = {
                i: b.words(u).tobytes().hex()
                for i, u in enumerate(loc)
                if b.debit[u] + b.credit[u]
            }
            assert sum(len(bytes.fromhex(v)) for v in pages.values()) == int(
                b.credit.sum() + b.debit.sum()
            )
            cases[f"{schedule}/{name}"] = pages
    return dict(
        cases=cases,
        admissions=admissions,
        atTwelve=at_twelve,
        names=roster,
        chart=chart,
        clockCount=COUNT,
    )


if __name__ == "__main__":
    assert __debug__ and sys.argv[1:] in ([], ["--record"])
    for lv in (1, 202):
        data = acquire(lv)
        if lv == 202:
            assert data == acquire(202, 6)
        API["write_or_check"](
            f"mass_support/timed_modes/level{lv}.json.gz", data, bool(sys.argv[1:])
        )
    print(
        "Timed science, blank and science-only exposures replayed on Level 1 and two Level 202 collars."
    )
