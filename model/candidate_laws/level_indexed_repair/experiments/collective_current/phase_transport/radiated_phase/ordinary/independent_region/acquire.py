"""Run the registered detector on a disjoint absolute Level 202 region."""

from dataclasses import replace
from functools import cache
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
OLDER = run_path(str(HERE.parent / "acquire.py"))
RIG, PAY, SETTLE = OLDER["RIG"], OLDER["ACQ"]["BASE"]["PAY"], OLDER["Settlement"]
from opening import Opening, _check_contacts  # noqa: E402

REG = RIG["LAB"]["discs"]["region"]
GRID, NEAR, REGION = (REG[k] for k in ("grid", "neighbours", "region"))
OLD, SHIFT, RADIUS = 32590, 4**8, 44
HOME = OLD + SHIFT
OLD_IDS, OFFSETS, CONTACTS = RIG["layout"](202)
IDS = {p: u + 2 * SHIFT for p, u in OLD_IDS.items()}
PATHS = [[(IDS[a], IDS[b]) for a, b in zip(path, path[1:])] for path in RIG["PATHS"]]
SOURCE = 2 * HOME
PRIMARY = range(1477, 1485)
SEARCH = range(1485, 1741)


@cache
def mesh():
    old = REGION(OLD, RADIUS)
    dist = REGION(HOME, RADIUS)
    assert set(dist) == {h + SHIFT for h in old} and set(dist).isdisjoint(old)
    assert min(dist) > 3 and not GRID["protected"](202).intersection(dist)
    for h in old:
        assert NEAR(h + SHIFT) == tuple(v + SHIFT for v in NEAR(h))
    assert all(not GRID["drains"](202, u) for u in IDS.values())
    names = [0, 3, *sorted(dist)]
    ids = {2 * h + p: 2 * i + p for i, h in enumerate(names) for p in (0, 1)}
    sink = len(ids)
    near = np.full((sink + 1, 3), sink, dtype=np.int32)
    active = np.zeros(sink + 1, dtype=bool)
    for u, i in ids.items():
        if GRID["drains"](202, u):
            continue
        active[i] = True
        for k in range(3):
            v, _ = GRID["door"](202, u, k)
            if v in ids and not GRID["drains"](202, v):
                near[i, k] = ids[v]
    _check_contacts(near, active, sink)
    prior = np.sort(near, axis=1)
    prior[prior == sink] = -1
    a = Opening(
        202,
        1,
        0,
        names,
        [],
        3,
        near,
        sink,
        4 * active.astype(np.int32),
        np.zeros(sink + 1, np.int32),
        active,
        np.zeros(sink + 1, np.uint8),
        prior,
        None,
    )
    return a, ids, dist


def hands(seed):
    a, ids, _ = mesh()
    physical = np.random.default_rng(seed).integers(
        3, size=2 * (max(a.names) + 1), dtype=np.int32
    )
    hand = a.hand.copy()
    for u, i in ids.items():
        hand[i] = physical[u]
    checks = []
    for path in PATHS:
        checks.append([int(a.near[ids[u], hand[ids[u]]]) == ids[v] for u, v in path])
    return hand, checks, physical


def ordinary(seed):
    a, ids, dist = mesh()
    hand, checks, physical = hands(seed)
    a = replace(a, seed=seed, hand=hand)
    diff = sum(
        int(physical[u] != physical[u - 2 * SHIFT]) for u in ids if u // 2 in dist
    )
    programs = {"blank": [], "local": None}
    if all(path[-1] for path in checks):
        programs.update(
            twoLeft=PATHS[0][-1:],
            twoRight=PATHS[1][-1:],
            twoIn=[path[-1] for path in PATHS],
        )
    if all(all(path) for path in checks):
        programs.update(
            left=PATHS[0],
            right=PATHS[1],
            both=PATHS[0] + PATHS[1],
            swapped=PATHS[1] + PATHS[0],
        )
    return dict(
        checks=checks,
        different=diff,
        arms={key: run(a, ids, jobs) for key, jobs in programs.items()},
    )


def run(a, ids, program, delay=0):
    bank = SETTLE(a)
    if delay:
        v = IDS[CONTACTS(RIG["CENTRE"])[1]]
        mark = 3 + list(bank.priority[ids[SOURCE]]).index(ids[v])
        for _ in range(16):
            if mark in bank.words(ids[SOURCE]):
                break
            bank.advance(limit=1)
        else:
            raise AssertionError("Source mark unavailable")
    paid = []
    if program is None:
        paid.append(PAY(bank, ids[SOURCE]))
        paid.append(PAY(bank, ids[int(paid[0][1])]))
    else:
        for u, v in program:
            ticket = PAY(bank, ids[u])
            assert ticket and list(map(int, ticket[:2])) == [u, v]
            paid.append(ticket)
    bank.advance()
    assert bank.settled
    roster = set(IDS.values()) | {int(u) for t in paid for u in t[:2]}
    return dict(
        payments=paid,
        books={str(u): bank.words(ids[u]).tobytes().hex() for u in sorted(roster)},
    )


def striped():
    a, ids, dist = mesh()
    hand = a.hand.copy()
    stock = a.active.astype(np.int32)
    bearing = {HOME: 0}
    xy = {HOME: (0, 0)}
    for u, d in sorted(dist.items(), key=lambda p: p[1]):
        for k, v in enumerate(NEAR(u)):
            if d == RADIUS:
                break
            side = (k + bearing[u]) % 3
            pt = RIG["LAB"]["add"](xy[u], RIG["LAB"]["STEPS"][side], 1 - 2 * (d % 2))
            assert xy.setdefault(v, pt) == pt
            value = (side - NEAR(v).index(u)) % 3
            assert bearing.setdefault(v, value) == value
        i = ids[2 * u + d % 2]
        if a.active[i]:
            turn, extra = RIG["TABLE"][d % 2][xy[u][1] % 4]
            hand[i] = (turn - bearing[u]) % 3
            if d % 2 == 0:
                stock[i] += extra
    assert all(xy[u // 2] == p for p, u in IDS.items())
    a = replace(a, hand=hand, stock=stock)
    return {
        str(delay): {
            arm: run(a, ids, [edge for j in paths for edge in PATHS[j]], delay)
            for arm, paths in RIG["ARMS"].items()
        }
        for delay in (0, 1)
    }


def main():
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Use assertions; --record writes a missing archive.")
    old = REGION(OLD, RADIUS)
    new = REGION(HOME, RADIUS)
    geometry = dict(
        old=OLD,
        new=HOME,
        shift=SHIFT,
        radius=RADIUS,
        homes=len(new),
        collectors=[
            sorted(h for h in reg if GRID["drains"](202, 2 * h)) for reg in (old, new)
        ],
        sensors=[IDS[p] for p in RIG["STATIONS"]],
        clocks=[IDS[CONTACTS(p)[2]] for p in RIG["STATIONS"]],
    )
    rows = {}
    for seed in PRIMARY:
        rows[seed] = ordinary(seed)
        print("ordinary", seed, flush=True)
    screen = {}
    if not any(all(all(path) for path in r["checks"]) for r in rows.values()):
        for seed in SEARCH:
            _, checks, _ = hands(seed)
            screen[seed] = checks
            if all(all(path) for path in checks):
                rows[seed] = ordinary(seed)
                print("source-conditioned", seed, flush=True)
                break
    out = dict(geometry=geometry, ordinary=rows, screen=screen, positive=striped())
    raw = json.dumps(out, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if sys.argv[1:] and not path.exists():
        path.write_bytes(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw


if __name__ == "__main__":
    main()
