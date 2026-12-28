"""Release both prongs and independently survey the three receiving stations."""

from collections import deque
from dataclasses import replace
import gzip
from itertools import permutations
import json
from pathlib import Path
import runpy
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
prior = runpy.run_path(str(HERE.parent / "acquire.py"))
lab, sphere, issues, funded, prices = (
    prior[k] for k in ("lab", "sphere", "issues", "funded", "price")
)
U, F, W, P = (prior["LAB"][k] for k in ("U", "F", "W", "P"))
A, B, J, L, R, K = 32676882, 32676894, 32676893, 32674317, 32676889, 32676868
LANDMARKS = (U, J, L, R)
PARK = prior["LAB"]["PARK"][:7]
SPARE = prior["LAB"]["PARK"][-2:]


def routes(start):
    paths = {start: [start]}
    todo = deque([start])
    while todo:
        u = todo.popleft()
        if len(paths[u]) == 5:
            continue
        for v in sorted(sphere.chart(u)):
            if v not in paths and not sphere.drain(v // 2):
                paths[v] = paths[u] + [v]
                todo.append(v)
    return paths


def opening(bare, ids, residents, directions):
    stock = np.zeros_like(bare.a.stock)
    hand = np.zeros_like(bare.a.hand)
    for s in residents:
        assert not stock[ids[s]]
        stock[ids[s]] = 1
    for u, v in directions.items():
        side = sphere.chart(u).index(v)
        assert bare.near[ids[u], side] == ids[v]
        hand[ids[u]] = side
    cold = sphere.Settlement(
        replace(bare.a, hand=hand, stock=stock, mask=np.zeros_like(bare.a.mask))
    ).advance()
    assert cold.settled and not lab["counts"](cold).any()
    return cold


def flight(bare, ids, held, left, right, gaps, reverse):
    residents = [F, W, P, A, B]
    for i in gaps:
        residents[residents.index((A, B)[i])] = SPARE[i]
    directions = {F: U, U: F, W: A, P: B, A: left, B: right, J: K}
    for u in sphere.chart(F):
        if u != U:
            doors = sphere.chart(u)
            directions[u] = doors[(doors.index(F) + 1) % 3]
    cold = opening(bare, ids, residents, directions)
    n = 3 * (held + 1)
    grants = [F] * n + list(PARK[: 13 - n])
    bank = funded(cold, ids, grants)
    source = issues(bank, ids, [F] * n)
    prep = issues(bank, ids, [U])
    work = prices(bank, ids, [U])
    hit = issues(bank, ids, [F])
    before = lab["counts"](bank)
    bank.advance(reverse=reverse)
    assert bank.settled
    words = lab["delta"](bank, before)
    return dict(
        held=held,
        left=left,
        right=right,
        gaps=gaps,
        grants=grants,
        source=source,
        prep=prep,
        work=work,
        hit=hit,
        words=words,
        capturePrices=prices(bank, ids, [J, L, R, K]),
    )


def pilot(bare, ids, path):
    cold = opening(bare, ids, path[:-1], dict(zip(path, path[1:])))
    bank = funded(cold, ids, [path[0]])
    before = lab["counts"](bank)
    bank.advance()
    assert bank.settled
    return dict(route=path, grant=path[0], words=lab["delta"](bank, before))


def acquire(width):
    chart = {u: routes(u) for u in LANDMARKS}
    enrolled = set(PARK) | set(SPARE) | {F, W, P, A, B, K}
    for paths in chart.values():
        enrolled.update(paths)
    panels = []
    for priority in range(2):
        bare, ids, roster = lab["apparatus"](width, priority, False, enrolled)
        surveys = [pilot(bare, ids, chart[u][v]) for u, v in permutations(LANDMARKS, 2)]
        science = {}
        for reverse in (False, True):
            shots = [
                flight(bare, ids, held, left, right, [], reverse)
                for held in (1, 2)
                for left in (J, L)
                for right in (J, R)
            ]
            shots.extend(
                flight(bare, ids, 2, J, J, gaps, reverse) for gaps in ([0], [1], [0, 1])
            )
            science["reverse" if reverse else "forward"] = shots
        panels.append(
            dict(priority=priority, roster=roster, surveys=surveys, science=science)
        )
    return panels


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    data = acquire(5)
    assert data == acquire(9)
    raw = json.dumps(data, separators=(",", ":"), sort_keys=True).encode()
    path = HERE / "books.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as stream:
            stream.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print("Both collars reproduced all free flights and reciprocal pilot books.")
