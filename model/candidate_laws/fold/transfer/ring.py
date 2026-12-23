"""Relay one equatorial direction through four occupied Fold receivers."""

from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction as Q
from functools import lru_cache
from hashlib import sha256
from pathlib import Path
import json

from .. import law, relay, run
from .echo import handoff
from .inverse import contrasts, infer
from .source import observe, read, screens, X

KEYS = tuple((6, k) for k in (0, 3, 9, 10, 4))
START = {20: 430000000, 80: 440000000}
FIT = Path(__file__).with_name("ring.json")
HELD = Path(__file__).with_name("ring_held.json")


def settings(signs):
    i = 2 * int(signs[0] > 0) + int(signs[1] > 0)
    d = [X] * 4
    d[i] = (Q(2, 3), Q(2, 3), Q(1, 3))
    d[(i + 2) % 4] = (Q(2, 3), Q(-1, 3), Q(2, 3))
    return d


@lru_cache(maxsize=2)
def selection(size):
    g = screens()[size]
    a, b = g.desk[KEYS[0]]
    packets = []
    for reverse in (False, True):
        desk = relay.Desk(g, START[size], reverse)
        handoff(desk, KEYS[0], relay.Home(a, X), b, X)
        packets.append(run.pack(desk.pages))
    assert packets[0] == packets[1]
    return observe(packets[0], size), sha256(run.encode(packets[0])).hexdigest()


def release(size, seed, position, axis, reverse):
    g = screens()[size]
    desk = relay.Desk(g, seed, reverse)
    d = settings(selection(size)[0])

    def local(i):
        key = KEYS[i]
        a, b = g.desk[key]
        return handoff(desk, key, relay.Home(a, X), b, d[i])

    if position is not None:
        tip = local(position)
        key = KEYS[position]
    else:
        tips = [local(i) for i in range(4)]
        start = g.desk[KEYS[0]][0]
        tip = relay.Home(start, X)
        for key, target in zip(KEYS, tips + [relay.Home(start, X)], strict=True):
            sender = tip.owner
            assert g.desk[key] == (sender, target.owner)
            s = relay.join(desk, key, target, tip)
            relay.release(desk, key, target, sender, X, s)
            tip = target
    j = 0 if axis == "pairs" else "XYZ".index(axis)
    relay.release(desk, key, tip, tip.owner, law.axes[j], 1, last=True)
    rows = run.pack(desk.pages)
    signs = observe(rows, size)
    values = contrasts(signs, axis) if position is None else (read(j, signs)[0],)
    return values, sha256(run.encode(rows)).digest()


def schedule(held):
    for size, origin in START.items():
        seed = origin + 1
        cohorts = [(None, d, 3072) for d in "XYZ"] + [(None, "pairs", 1536)]
        cohorts.extend((i, d, 512) for i in range(4) for d in "XYZ")
        for index, (position, axis, n) in enumerate(cohorts):
            if (index >= 3) == held:
                for j in range(0, n, 128):
                    yield size, index, seed + j, position, axis
            seed += n


def batch(args):
    size, index, start, position, axis = args
    digest = sha256()
    total = None
    for seed in range(start, start + 128):
        values, raw = release(size, seed, position, axis, size == 80)
        if seed == start:
            assert release(size, seed, position, axis, size != 80) == (values, raw)
        if total is None:
            total = [0] * len(values)
        total = [a + b for a, b in zip(total, values, strict=True)]
        digest.update(raw)
    return size, index, total, digest.digest()


def collect(held, workers):
    tables = {size: {} for size in START}
    digests = {size: sha256() for size in START}
    with ProcessPoolExecutor(max_workers=workers) as pool:
        for size, i, vals, digest in pool.map(batch, schedule(held)):
            old = tables[size].setdefault(i, [0] * len(vals))
            tables[size][i] = [x + y for x, y in zip(old, vals, strict=True)]
            digests[size].update(digest)
    return {
        str(size): dict(
            selector=list(selection(size)[0]),
            opening=selection(size)[1],
            sums=list(tables[size].values()),
            digest=digests[size].hexdigest(),
        )
        for size in START
    }


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=2)
    parser.add_argument("--held", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        raise RuntimeError("Enable replay checks")
    if args.held:
        for record in json.loads(FIT.read_text()).values():
            infer(record["sums"])
    file = HELD if args.held else FIT
    data = collect(args.held, args.workers)
    if file.exists():
        assert json.loads(file.read_text()) == data
    else:
        with file.open("x") as f:
            print(json.dumps(data, indent=2), file=f)
    for size, record in data.items():
        print(size, record["selector"], record["sums"])
        if not args.held:
            print(
                [
                    [tuple(round(x, 4) for x in pair) for pair in row]
                    for row in infer(record["sums"])[0]
                ]
            )
