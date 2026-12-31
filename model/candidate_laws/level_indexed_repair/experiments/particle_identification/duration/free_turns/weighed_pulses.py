"""Separate calibration releases around both ends of the weighed B flight."""

import argparse
from dataclasses import replace
import gzip
from hashlib import sha256
import json
from pathlib import Path
from random import Random
from runpy import run_path

import numpy as np

HERE = Path(__file__).resolve().parent
B = run_path(str(HERE / "bond.py"))
P, N, K = B["P"], B["N"], B["K"]


def collar(radius):
    inside = {N, K}
    for _ in range(radius):
        inside |= {v for u in inside for v in P.chart(u)}
    return inside


def probes():
    sites = sorted(collar(8))
    assert len(sites) == 122 and all(not P.drain(u // 2) for u in sites)
    for seed in range(194, 215):
        rng = Random(seed)
        yield str(seed), {u: (1 + int(4*rng.random()), rng.randrange(3)) for u in sites}


def returns():
    study = run_path(str(HERE / "weighed_time.py"))
    for p, u, v in study["targets"]():
        doors = P.chart(p)
        placed = {p: (2, doors.index(u))}
        for x in doors:
            back = P.chart(x).index(p)
            side = [P.chart(x)[(back+i) % 3] for i in (1, 2)]
            placed[x] = (2 if x != u and p % 2 == 0 else 1, back)
            for y in side:
                dose = 4 if x != u and p % 2 and y == side[0] else 1
                placed[y] = dose, P.chart(y).index(x)
        assert len(placed) == 10 and all(not P.drain(x // 2) for x in placed)
        assert P.chart(u)[(placed[u][1]+1) % 3] == v
        yield str(u), placed


def boundary():
    sites = sorted(u for u in collar(10) if not P.drain(u // 2))
    for seed in range(215, 223):
        rng = Random(seed)
        yield str(seed), {u: (1 + int(3*rng.random()), rng.randrange(3)) for u in sites}
    # The middle register pays the two working neighbours together.
    p, x, u = 33358340, 32670723, 33358343
    assert P.chart(p)[:2] == (x, u)
    yield "pair", {p: (1, 0), x: (4, P.chart(x).index(p)), u: (4, P.chart(u).index(p))}


def bursts():
    reader = run_path(str(HERE / "weighed_burst.py"))
    for stem, (s, a, b, t, d, c) in reader["routes"]():
        outside, = set(P.chart(t)) - {b, d}
        placed = {x: (1, P.chart(x).index(y)) for x, y in ((a, b), (b, t), (c, d), (d, t))}
        placed[t] = 0, P.chart(t).index(outside)
        for hand in range(3):
            yield f"{stem}/{hand}", {**placed, s: (4, hand)}


def releases(radius, reverse, settings, *, reverse_at=None):
    base = P.native_map(collar(radius))
    names = {2*j+i: 2*h+i for j, h in enumerate(base.names) for i in (0, 1)}
    ids = {h: j for j, h in names.items()}
    if reverse_at is not None:
        priority = base.priority.copy()
        i = ids[reverse_at]
        priority[i] = priority[i, ::-1].copy()
        base = replace(base, priority=priority)
    for key, placed in settings:
        stock = np.zeros_like(base.stock)
        hand = base.hand.copy()
        for u, (amount, door) in placed.items():
            stock[ids[u]] = amount
            hand[ids[u]] = door
        opening = replace(base, stock=stock, hand=hand, mask=np.zeros_like(base.mask))
        run = P.Settlement(opening).advance(reverse=reverse)
        assert run.settled
        books, chart = {}, {}
        for j in np.flatnonzero(run.credit[:-1] + run.debit[:-1]):
            u = names[j]
            ports = [names.get(int(v), -1) for v in base.near[j]]
            order = [names.get(int(v), -1) for v in base.priority[j]]
            # Even a silent truncated edge could change a payer's slot.
            assert ports == [-1 if P.drain(v // 2) else v for v in P.chart(u)]
            assert order == sorted(ports, reverse=(u != reverse_at))
            chart[str(u)] = [ports, order]
            books[str(u)] = run.words(j).tobytes().hex()
        yield key, chart, books


def collect(settings, *, reverse_at=None):
    chart, pulses = {}, {}
    for radius, reverse in ((24, False), (26, True)):
        for key, local, books in releases(radius, reverse, settings(), reverse_at=reverse_at):
            for u, pair in local.items():
                assert chart.setdefault(u, pair) == pair
            assert pulses.setdefault(key, books) == books
    assert not {str(0), str(P.BEA)}.intersection(chart)
    return dict(chart=chart, pulses=pulses)


def main(record, name, settings):
    data = collect(settings)
    path = HERE / name
    if record:
        with path.open("xb") as writer:
            text = json.dumps(data, sort_keys=True, separators=(",", ":"))
            writer.write(gzip.compress(text.encode(), mtime=0))
    assert json.loads(gzip.decompress(path.read_bytes())) == data
    print(len(data["chart"]), path.stat().st_size, sha256(path.read_bytes()).hexdigest())


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    variant = parser.add_mutually_exclusive_group()
    variant.add_argument("--repeat", action="store_true")
    variant.add_argument("--network", action="store_true")
    variant.add_argument("--burst", action="store_true")
    args = parser.parse_args()
    if args.network:
        main(args.record, "weighed_network.json.gz", boundary)
    elif args.burst:
        main(args.record, "weighed_burst.json.gz", bursts)
    elif args.repeat:
        main(args.record, "weighed_repeats.json.gz", returns)
    else:
        main(args.record, "weighed_pulses.json.gz", probes)
