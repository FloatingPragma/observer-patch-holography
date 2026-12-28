"""Trace a free return on the two registered proper half-turn arcs."""

import argparse
from dataclasses import replace
import gzip
from itertools import product
import json
from pathlib import Path
import sys

import numpy as np


HERE = Path(__file__).resolve().parent
PARTICLES = HERE.parents[3]
sys.path.insert(0, str(PARTICLES / "energy/recoil"))
import sphere


def apparatus():
    earlier = json.loads((PARTICLES / "matter/spin/readings.json").read_bytes())
    h = [2 * home + i % 2 for i, home in enumerate(earlier["hexagon"])]

    def outside(i):
        (point,) = set(sphere.chart(h[i])) - set(h)
        return point

    b, d = outside(3), outside(2)
    occupied = {*h, *(outside(i) for i in range(6))}
    witness = min(
        v for v in sphere.chart(d) if v not in occupied and not sphere.drain(v // 2)
    )
    closer, stop = sorted(set(sphere.chart(witness)) - {d})
    assert not {closer, stop} & occupied and not any(
        sphere.drain(v // 2) for v in (closer, stop)
    )
    assert set(sphere.chart(h[1])).isdisjoint(sphere.chart(h[4]))
    return dict(
        ring=h, firstReader=b, capture=d, work=witness, closer=closer, stop=stop
    )


def opening(sites, width, sense, reporters, reverse):
    h = sites["ring"]
    b, d, w, c, z = (
        sites[x] for x in ("firstReader", "capture", "work", "closer", "stop")
    )
    aim = {
        h[0]: h[sense],
        h[1]: h[2],
        h[2]: h[3],
        h[3]: b,
        h[4]: h[3],
        h[5]: h[4],
        b: h[3],
        d: w,
        c: w,
        w: z,
    }
    vacancies = set(sphere.chart(h[1])) | set(sphere.chart(h[4]))
    cover = set(aim) | set(aim.values()) | vacancies
    for _ in range(width):
        cover |= {v for u in cover for v in sphere.chart(u)}
    base = sphere.native_map(cover)
    ids = {
        2 * home + lane: 2 * i + lane
        for i, home in enumerate(base.names)
        for lane in (0, 1)
    }
    cash = np.zeros_like(base.stock)
    hand = base.hand.copy()
    for u, v in aim.items():
        cash[ids[u]] = int(u not in vacancies | {d, w})
        hand[ids[u]] = sphere.chart(u).index(v)
        assert int(base.near[ids[u], hand[ids[u]]]) == ids[v]
    priority = np.sort(base.priority, axis=1)
    if reverse:
        priority = priority[:, ::-1]
    # Re-seat the native readers, preserving physical doors and payer priority.
    even = ids[h[2]] if reporters[0] else 0
    odd = ids[h[5]] if reporters[1] else base.bea
    perm = np.arange(base.sink + 1, dtype=np.int32)
    names = base.names.copy()
    if even:
        perm[[0, 1, even, even + 1]] = (even, even + 1, 0, 1)
        names[0], names[even // 2] = names[even // 2], names[0]
    ranked = priority[perm]
    model = replace(
        base,
        names=names,
        near=perm[base.near[perm]],
        priority=np.where(ranked < 0, -1, perm[ranked]),
        stock=cash[perm],
        hand=hand[perm],
        active=base.active[perm],
        mask=np.zeros_like(base.mask),
        sources=perm[base.sources].tolist(),
        bea=int(perm[odd]),
    )
    return sphere.Settlement(model).advance(), {u: int(perm[i]) for u, i in ids.items()}


def local(bank, idx):
    return dict(
        words=bank.words(idx).tobytes().hex(),
        credit=int(bank.credit[idx]),
        debit=int(bank.debit[idx]),
        marks=bank.known[idx].tolist(),
        pages=bank.page[idx].tolist(),
    )


def stage(start, ids, grants, roster, watch=None):
    additions = [ids[u] for u in grants]
    bank = sphere.reserve(start, additions)
    sphere.advance_reserved(bank, additions, limit=1 if watch is not None else -1)
    first = None
    if watch is not None:
        idx = ids[watch]
        while bank.credit[idx] == start.credit[idx]:
            assert not bank.settled
            bank.advance(limit=1)
        first = local(bank, idx)
        bank.advance()
    begins = start.debit + start.credit
    changed = np.flatnonzero(bank.credit + bank.debit != begins)
    books = {}
    for i in changed:
        station = 2 * bank.a.names[i // 2] + int(i % 2)
        doors = list(sphere.chart(station))
        priorities = [
            2 * bank.a.names[k // 2] + int(k % 2) for k in bank.priority[i] if k >= 0
        ]
        assert set(priorities) == {v for v in doors if not sphere.drain(v // 2)}
        assert roster.setdefault(str(station), [doors, priorities]) == [
            doors,
            priorities,
        ]
        books[str(station)] = bank.words(i)[int(begins[i]) :].tobytes().hex()
    assert bank.settled
    return bank, books, first


def acquire(width):
    s = apparatus()
    h, b, d, w, c = (s[k] for k in ("ring", "firstReader", "capture", "work", "closer"))
    rosters, trials = [{}, {}], []
    for reverse, sense, active in product((0, 1), (-1, 1), product((0, 1), repeat=2)):
        cold, ids = opening(s, width, sense, active, reverse)
        roster = rosters[reverse]
        for x, y in product((0, 1), repeat=2):
            grants = []
            for setting, payer in ((x, h[1]), (y, h[4])):
                grants.extend([payer] * 3 if setting else sphere.chart(payer))
            ready, setup, _ = stage(cold, ids, grants, roster)
            for u in (h[1], h[4]):
                assert ready.hand[ids[u]] == cold.hand[ids[u]]
                assert all(ready.stock[ids[v]] == 1 for v in sphere.chart(u))
            for mode in ("flight", "blank", "deposit"):
                release = {"flight": [h[0]], "blank": [], "deposit": [d]}[mode]
                caught, flight, at_b = stage(
                    ready, ids, release, roster, b if mode == "flight" else None
                )
                at_d = local(caught, ids[d])
                paid, challenge, _ = stage(caught, ids, [d], roster)
                at_w = local(paid, ids[w])
                _, closing, _ = stage(paid, ids, [c], roster)
                trials.append(
                    dict(
                        reverse=reverse,
                        sense=sense,
                        active=active,
                        offsets=[x, y],
                        mode=mode,
                        setup=setup,
                        flight=flight,
                        challenge=challenge,
                        closing=closing,
                        atB=at_b,
                        atD=at_d,
                        atW=at_w,
                    )
                )
    return dict(sites=s, rosters=rosters, trials=trials)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--record", action="store_true")
    args = cli.parse_args()
    data = acquire(2)
    assert data == acquire(4)
    raw = json.dumps(data, separators=(",", ":"), sort_keys=True).encode()
    target = HERE / "books.json.gz"
    if args.record and not target.exists():
        target.write_bytes(gzip.compress(raw, mtime=0))
    assert gzip.decompress(target.read_bytes()) == raw
    print(f"{len(data['trials'])} exposures agree on both collars.")
