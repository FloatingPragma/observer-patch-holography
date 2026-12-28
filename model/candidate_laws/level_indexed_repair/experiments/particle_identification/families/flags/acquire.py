"""Measure portal transport and two successive turns with ordinary service."""

from dataclasses import replace
from functools import cache
from itertools import product
import gzip
import json
import sys

import numpy as np
from geometry import HERE, Opening, Settlement, collector, neighbors, star, working
from continuation import reserve, advance_reserved


@cache
def apparatus(level, v, wide, bus):
    _, ring, outlets = star(level, v)
    homes = set(ring) | set(outlets)
    routes = {}
    detector = None
    if bus:
        hub, detector, tree = collector(level, v)
        for h in outlets:
            if not working(level, h):
                continue
            for lane in (0, 1):
                u = 2 * h + lane
                while u != detector:
                    nxt = tree[u]
                    routes[u] = nxt
                    homes.update((u // 2, nxt // 2))
                    u = nxt
    for _ in range(2 + wide):
        homes.update(h for u in list(homes) for h in neighbors(level, u))
    homes.update([0, neighbors(level, 0)[1]])
    names = sorted(homes)
    ids = {h: i for i, h in enumerate(names)}

    def loc(u):
        return 2 * ids[u // 2] + u % 2

    n = 2 * len(names)
    near = np.full((n + 1, 3), n, dtype=np.int32)
    active = np.zeros(n + 1, dtype=bool)
    for h in names:
        if not working(level, h):
            continue
        for lane in (0, 1):
            u = loc(2 * h + lane)
            active[u] = True
            for k, nbr in enumerate(neighbors(level, h)):
                if nbr in ids and working(level, nbr):
                    near[u, k] = loc(2 * nbr + 1 - lane)
    priority = np.sort(near, axis=1)
    priority[priority == n] = -1
    hands = np.zeros(n + 1, dtype=np.int32)
    for u, w in routes.items():
        hands[loc(u)] = neighbors(level, u // 2).index(w // 2)
    for j, h in enumerate(ring):
        if working(level, outlets[j]):
            t = outlets[j]
        else:
            choices = []
            for k in ((j - 1) % 5, (j + 1) % 5):
                near_elbow = neighbors(level, ring[k])
                if (
                    working(level, outlets[k])
                    and near_elbow[(near_elbow.index(h) + 1) % 3] == outlets[k]
                ):
                    choices.append(ring[k])
            assert len(choices) == 1
            t = choices[0]
        hands[loc(2 * h)] = hands[loc(2 * h + 1)] = neighbors(level, h).index(t)
    mesh = Opening(
        level,
        1,
        1477,
        names,
        [],
        loc(2 * neighbors(level, 0)[1] + 1),
        near,
        n,
        active.astype(np.int32),
        hands,
        active,
        np.zeros(n + 1, np.uint8),
        priority,
        None,
    )
    return mesh, loc, ring, detector


def words(bank):
    names = bank.a.names
    return {
        str(2 * names[u // 2] + u % 2): bank.words(u).tobytes().hex()
        for u in map(int, np.flatnonzero(bank.credit + bank.debit))
    }


def flight(level, v, source, turns, mode, wide):
    bus = mode != "count"
    mesh, loc, ring, detector = apparatus(level, v, wide, bus)
    hand = mesh.hand.copy()
    stock = mesh.stock.copy()
    mask = mesh.mask.copy()
    stock[loc(2 * ring[source])] += 1
    if bus:
        (sign,) = turns
        hand[loc(2 * ring[source])] = neighbors(level, ring[source]).index(
            ring[(source + sign) % 5]
        )
    else:
        # One physical apparatus at fixed settings for every possible input.
        for lane, sign in enumerate(turns):
            for j, h in enumerate(ring):
                hand[loc(2 * h + lane)] = neighbors(level, h).index(
                    ring[(j + sign) % 5]
                )
    if bus:
        assert len(turns) == 1
        for k, h in enumerate(ring):
            mask[loc(2 * h + 1)] = (
                0 if mode == "blank" else 1 << ((k + (mode == "shift")) % 5)
            )
    bank = Settlement(replace(mesh, stock=stock, hand=hand, mask=mask))
    bank.advance(limit=len(turns))
    assert bank.debit.sum() == bank.credit.sum() == len(turns)
    if bus:
        while bank.credit[loc(detector)] == 0:
            assert bank.progress[0] < 100 and not bank.settled
            bank.advance(limit=1)
        assert bank.credit[loc(detector)] == 1
    else:
        target_lane = len(turns) % 2
        grants = {
            loc(2 * h + lane): 1 if lane == target_lane else 3
            for h in ring
            for lane in (0, 1)
        }
        bank = reserve(bank, grants)
        advance_reserved(bank, grants, limit=2)
    return words(bank)


def acquire(level):
    cases = {}
    configurations = {}
    rosters = {}
    for v in range(12):
        cycle, ring, outlets = star(level, v)
        hub, detector, _ = collector(level, v)
        configurations[v] = dict(
            cycle=cycle, ring=ring, outlets=outlets, hub=hub, detector=detector
        )
        for source in range(5):
            trials = [(t, "count") for n in (1, 2) for t in product((-1, 1), repeat=n)]
            trials.extend(
                ((s,), mode) for s in (-1, 1) for mode in ("tags", "shift", "blank")
            )
            for turns, mode in trials:
                k = f"{v}/{source}/{''.join('+' if s > 0 else '-' for s in turns)}/{mode}"
                primary = flight(level, v, source, turns, mode, False)
                assert primary == flight(level, v, source, turns, mode, True)
                cases[k] = primary
                for physical in primary:
                    if physical not in rosters:
                        u = int(physical)
                        rosters[physical] = [
                            2 * h + 1 - u % 2 if working(level, h) else None
                            for h in neighbors(level, u // 2)
                        ]
    return dict(level=level, stars=configurations, rosters=rosters, cases=cases)


if __name__ == "__main__":
    for level in (202, 201):
        raw = json.dumps(acquire(level), separators=(",", ":"), sort_keys=True).encode()
        path = HERE / f"books-{level}.json.gz"
        if "--write" in sys.argv:
            path.write_bytes(gzip.compress(raw, mtime=0))
        else:
            assert raw == gzip.decompress(path.read_bytes())
        print(f"Reproduced both collars for every ring at level {level}.", flush=True)
