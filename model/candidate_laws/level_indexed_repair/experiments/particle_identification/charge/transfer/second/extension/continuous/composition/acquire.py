"""Acquire two independently funded captures and their local task-price records."""

from dataclasses import replace
import gzip
from itertools import product
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
first = run_path(str(HERE.parent / "acquire.py"))
physical = first["physical"]
chart = physical.chart
prices = first["base"]["common"]["prices"]
A, M, B, X = 33360944, 33360946, 33360951, 33360948
ARMS, Y = first["ARMS"], first["Y"]


def apparatus(width, reverse, gap):
    guide = {}
    for arm in ARMS:
        opening = {}
        for u, v in zip(arm, arm[1:]):
            opening.setdefault(u, v)
        for u, v in opening.items():
            assert guide.setdefault(u, v) == v
    guide[Y] = first["OUT"]
    for donor in (A, M):
        sides = chart(donor)
        k = sides.index(B)
        p, q = sides[(k + 1) % 3], sides[(k + 2) % 3]
        assert not {donor, p, q} & guide.keys()
        guide.update({donor: p, p: donor, q: donor})
    guide[B] = X
    left = {Y}
    for _ in range(4):
        left |= {v for u in left for v in chart(u) if not physical.drain(v // 2)}
    sites = sorted(left | guide.keys() | {X})
    cover = set(sites)
    for _ in range(width):
        cover |= {v for u in cover for v in chart(u)}
    mesh = physical.native_map(cover)
    ids = {2 * h + k: 2 * i + k for i, h in enumerate(mesh.names) for k in (0, 1)}
    stock = np.zeros_like(mesh.stock)
    hand = np.zeros_like(mesh.hand)
    vacancies = {Y, X} | ({32674310, B} if gap else set())
    for u, v in guide.items():
        stock[ids[u]] = int(u not in vacancies)
        hand[ids[u]] = chart(u).index(v)
        assert mesh.near[ids[u], hand[ids[u]]] == ids[v]
    prio = np.sort(mesh.near, axis=1)
    if reverse:
        prio[prio == mesh.sink] = -1
        prio = np.sort(prio, axis=1)[:, ::-1].copy()
    prio[prio == mesh.sink] = -1
    cold = physical.Settlement(
        replace(
            mesh, stock=stock, hand=hand, priority=prio, mask=np.zeros_like(mesh.mask)
        )
    ).advance()
    return cold, ids, sites


def run(width):
    rosters = [{}, {}]
    openings, cases = {}, {}
    for k, roster in enumerate(rosters):
        for gap in (False, True):
            cold, ids, sites = apparatus(width, bool(k), gap)
            prefix = f"{k}/{int(gap)}"
            openings[prefix] = prices(cold, ids, sites, roster, through_cost=True)
            for s, t in product([None, *(v[0] for v in ARMS)], [None, A, M, B]):
                grants = [ids[u] for u in (s, t) if u is not None]
                bank = physical.reserve(cold, grants)
                physical.advance_reserved(bank, grants)
                assert bank.settled
                entries = {
                    u: bank.words(ids[u]).tobytes().hex()
                    for u in sites
                    if len(bank.words(ids[u]))
                }
                assert sum(map(len, entries.values())) // 2 == sum(bank.credit) + sum(
                    bank.debit
                )
                cases[f"{prefix}/{s}/{t}"] = {
                    "words": entries,
                    "prices": prices(bank, ids, sites, roster, through_cost=True),
                }
    return dict(rosters=rosters, openings=openings, cases=cases)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. Use --record to create a missing archive.")
    result = run(4)
    assert result == run(7)
    raw = json.dumps(result, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if sys.argv[1:] and not path.exists():
        with path.open("xb") as output:
            output.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print("64 native releases match at collar widths four and seven.")
