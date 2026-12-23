"""Separately prepare, calibrate and transfer a Fold direction at C."""

from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction as Q
from functools import lru_cache
from hashlib import sha256
from itertools import product
from math import prod
from pathlib import Path
import json

from .. import architecture, law, relay, run
from .echo import AB, BC, handoff
from .service import X, Z

SOURCES = ((Q(3, 5), Q(4, 5), 0), (Q(3, 5), 0, Q(4, 5)), X)
LOCAL = Path(__file__).with_name("calibration.json")
HELD = Path(__file__).with_name("source.json")
screens = lru_cache(maxsize=1)(architecture.bind)


def prepare(g, seed, d, axis, direct, reverse):
    a, b = g.desk[AB]
    common, c = g.desk[BC]
    assert common == b
    desk = relay.Desk(g, seed, reverse)
    source = handoff(desk, BC, relay.Home(b, X), c, d)
    if direct:
        relay.release(desk, BC, source, c, axis, 1, last=True)
    else:
        first = handoff(desk, AB, relay.Home(a, X), b, X)
        # Reuse the prepared pole. No read, replacement or new input at C.
        s = relay.join(desk, BC, source, first)
        relay.release(desk, BC, source, b, X, s)
        third = handoff(desk, BC, source, b, X)
        last = handoff(desk, AB, third, a, X)
        relay.release(desk, AB, last, a, axis, 1, last=True)
    return run.pack(desk.pages)


def observe(rows, size):
    signs = []
    for _, _, packet in rows:
        a, b = packet[0][1]
        assert (
            a == b and len(packet) == size and all(pair == (a, b) for _, pair in packet)
        )
        assert abs(a[0][12]) == 53
        signs.append(a[0][12] // 53)
    return tuple(signs)


def read(axis, signs):
    """No preparation label or direction values enter this correction."""
    s, h = signs[:2]
    base = (h, -h * s, h * s)[axis] * signs[-1]
    if len(signs) == 3:
        return base, 1
    if len(signs) != 11:
        raise ValueError("Unknown report")
    parity, release = signs[2:-1:2], signs[3:-1:2]
    z, x = prod(parity), prod(release)
    return base * (x, x * z, z)[axis], parity[0] * parity[1]


def batch(args):
    size, direct, i, j, block = args
    start = (
        (410000000 if size == 20 else 420000000)
        + 512 * (9 * int(not direct) + 3 * i + j)
        + 64 * block
    )
    g = screens()[size]
    digest = sha256()
    cells = [0] * 4
    for seed in range(start, start + 64):
        args = (g, seed, SOURCES[i], law.axes[j], direct)
        rows = prepare(*args, size == 80)
        raw = run.encode(rows)
        if seed == start:
            assert raw == run.encode(prepare(*args, size != 80))
        digest.update(sha256(raw).digest())
        bit, frame = read(j, observe(rows, size))
        cells[int(bit > 0) + 2 * int(frame > 0)] += 1
    return str(size), i, j, cells, digest.digest()


def collect(direct, workers):
    tables = {}
    digests = {}
    tasks = product((20, 80), (direct,), range(3), range(3), range(8))
    with ProcessPoolExecutor(max_workers=workers) as pool:
        for size, i, j, counts, digest in pool.map(batch, tasks):
            if size not in tables:
                tables[size] = [[[0] * 4 for _ in range(3)] for _ in SOURCES]
                digests[size] = sha256()
            for k, v in enumerate(counts):
                tables[size][i][j][k] += v
            digests[size].update(digest)
    return {
        size: dict(counts=table, digest=digests[size].hexdigest())
        for size, table in tables.items()
    }


def contrast(cells, weighted):
    a, b, c, d = cells
    return Q((a - b if weighted else b - a) + d - c, a + b + c + d)


def rates(row, weighted):
    return [float(contrast(r, weighted and j > 0)) for j, r in enumerate(row)]


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=2)
    parser.add_argument("--local", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        raise RuntimeError("Enable replay checks")
    if not args.local and not LOCAL.exists():
        raise FileNotFoundError("Run with --local first")
    file = LOCAL if args.local else HELD
    result = collect(args.local, args.workers)
    if file.exists():
        assert json.loads(file.read_text()) == result
    else:
        with file.open("x") as f:
            print(json.dumps(result, indent=2), file=f)
    for k, r in result.items():
        for row in r["counts"]:
            print(k, rates(row, False), rates(row, True))
