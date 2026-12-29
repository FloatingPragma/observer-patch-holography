"""Run a source, a held launch and a local replacement on four orbital guides."""

from dataclasses import replace
import gzip
import json
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
LAW = HERE.parents[2]
APERTURE = LAW / "experiments/particle_identification/matter/spin/turn_aperture"
sys.path[:0] = [str(APERTURE), str(LAW)]
from design import path
from read import group_and_stars
from continuation import advance_reserved, reserve
from engine import Settlement
from opening import prepare
from screen import Screen


def compose(a, b):
    return tuple(a[i] for i in b)


def fixture():
    faces, group, _ = group_and_stars()
    identity = tuple(range(12))
    halves = sorted(g for g in group if g != identity and compose(g, g) == identity)
    x, y = next((a, b) for a in halves for b in halves if a < b and compose(a, b) == compose(b, a))
    turns = [identity, x, y, compose(x, y)]
    assert len(set(turns)) == 4 and all(compose(a, b) in turns for a in turns for b in turns)
    screen, bank = Screen(3), prepare(3, stock=1)
    near = {
        int(u): [int(v) for v in row if v != bank.sink]
        for u, row in enumerate(bank.near) if bank.active[u]
    }
    destinations = []
    for g in turns:
        face = next(i for i, f in enumerate(faces) if set(f) == {g[v] for v in faces[0]})
        (home,) = [h for h in range(face * 64, (face + 1) * 64) if g[0] in screen.homes[h]]
        destinations.append(2 * home)
    source = destinations[0]
    blocked = set(destinations)
    launch = next(v for v in near[source] if len(near[v]) == 3 and v not in blocked)
    blocked.add(launch)
    instruments = []
    for target in destinations:
        witness, closer = next(
            (w, c) for w in near[target] if w not in blocked
            for c in near[w] if c not in blocked and c != w
        )
        instruments.append((witness, closer))
        blocked.update((witness, closer))
    paths = []
    for target in destinations:
        guide = path(source, target, blocked - {source, target}, near)
        assert guide
        paths.append(guide)
    return bank, dict(turns=turns, launch=launch, guides=paths, detectors=instruments)


def measure():
    bank, layout = fixture()
    cases, rosters = {}, {}
    launch = layout["launch"]
    for j, (guide, (w, closer)) in enumerate(zip(layout["guides"], layout["detectors"], strict=True)):
        source, target = guide[0], guide[-1]
        hand, stock = bank.hand.copy(), bank.stock.copy()
        stock[w] = 0
        chain = [launch, *guide, w]
        for u, v in [*zip(chain, chain[1:]), (closer, w)]:
            hand[u] = bank.near[u].tolist().index(v)
        mesh = replace(bank, hand=hand, stock=stock, mask=np.zeros_like(bank.mask))
        for arm, funding in (("launch", [launch]), ("held", []), ("replace", [target])):
            branch = reserve(Settlement(mesh).advance(), [*funding, closer])
            advance_reserved(branch, funding)
            assert branch.settled
            advance_reserved(branch, [closer], limit=0)
            while not branch.debit[closer]:
                branch.advance(limit=1)
            pages = {}
            for u in map(int, np.flatnonzero(branch.credit + branch.debit)):
                pages[u] = branch.words(u).tobytes().hex()
            for u in set(chain) | {closer}:
                rosters[u] = [bank.near[u].tolist(), bank.priority[u].tolist()]
            cases[f"{j}/{arm}"] = pages
    return dict(layout=layout, rosters=rosters, trials=cases)


if __name__ == "__main__":
    result = json.dumps(measure(), separators=(",", ":"), sort_keys=True).encode()
    archive = HERE / "books.json.gz"
    if sys.argv[1:] == ["--record"]:
        archive.write_bytes(gzip.compress(result, mtime=0))
    assert gzip.decompress(archive.read_bytes()) == result
    print("The twelve ordinary-repair releases and controls reproduce the books.")
