"""Drive a Fold hand from record positions in two local races."""

from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction as Q
from hashlib import sha256
from itertools import product
from math import prod
from pathlib import Path
import json

from .. import relay, run
from .echo import AB, BC, answer
from .local import TILTS
from .service import X, Y, Z
from .source import observe, screens
from .readback import recover

FILE = Path(__file__).with_name("race.json")
N = 1024
TURNS = ((Q(4, 5), Q(3, 5)), (Q(12, 13), Q(5, 13)))
SOURCES = tuple((u, 0, w) for w, u in TILTS[1:3])
LIMIT = 512


def source(desk, b, c, pole):
    here = relay.Home(b, X)
    relay.join(desk, BC, here, relay.Home(c, pole))
    relay.release(desk, BC, here, b, Z, 1, last=True)
    return answer(desk.pages[-2], b) * answer(desk.pages[-1], b)


def first_position(k, bit):
    width = (k - 1).bit_length()
    for _ in range(LIMIT):
        index = 0
        for _ in range(width):
            index = 2 * index + int(bit() > 0)
        if index < k:
            return index == 0
    raise RuntimeError("Unresolved uniform insertion")


def advance(desk, b, hand, turn, direction):
    relay.join(desk, AB, hand, relay.Home(b, X))
    parity = answer(desk.pages[-1], b)
    c, s = turn
    axis = (c, -parity * direction * s, 0) if direction else X
    relay.release(desk, AB, hand, b, axis, parity)


def drive(desk, b, hand, turn, draw, always):
    def bit():
        relay.release(desk, BC, relay.Home(b, X), b, Z, 1, last=True)
        return answer(desk.pages[-1], b)

    counts = []
    for direction in (1, -1):
        records = 0
        for k in range(1, LIMIT + 1):
            if draw() != direction:
                counts.extend((k - 1, records))
                break
            first = first_position(k, bit)
            records += int(first)
            advance(desk, b, hand, turn, direction if first or always else 0)
        else:
            raise RuntimeError("Unresolved source race")
    return tuple(counts)


def read(releases, last):
    return prod(releases) * last


def service(size, seed, i, j, t, reverse, always):
    g = screens()[size]
    a, b = g.desk[AB]
    common, c = g.desk[BC]
    assert b == common
    desk = relay.Desk(g, seed, reverse)
    hand = relay.Home(a, X)
    counts = drive(
        desk, b, hand, TURNS[j], lambda: source(desk, b, c, SOURCES[i]), always
    )
    relay.release(desk, AB, hand, a, (X, Y)[t], 1, last=True)
    rows = run.pack(desk.pages)
    signs = observe(rows, size)
    # The reader at A sees its B releases and its terminal sign only.
    reports = [
        x
        for (key, (who, _), _), x in zip(rows, signs, strict=True)
        if key == AB and who == b
    ]
    assert len(reports) == counts[0] + counts[2]
    result = read(reports, signs[-1])
    assert recover((row[0], x) for row, x in zip(rows, signs, strict=True)) == (
        result,
        counts,
    )
    return (result, counts, len(rows)), rows


def compare(left, right):
    assert len(left) == len(right)
    changes = 0
    for (key, q, words), (other, r, copy) in zip(left[:-1], right[:-1], strict=True):
        assert key == other and q[0] == r[0]
        if q == r:
            assert words == copy
        else:
            assert key == AB and q[1] == X
            changes += int(words != copy)
    assert left[-1][:2] == right[-1][:2]
    return changes


def batch(job):
    size, i, j, t, part = job
    start = (
        (530000000 if size == 20 else 540000000) + N * (4 * i + 2 * j + t) + 32 * part
    )
    digest = sha256()
    totals = [0] * 8
    for seed in range(start, start + 32):
        args = (size, seed, i, j, t)
        result, rows = service(*args, size == 80, False)
        if seed == start:
            assert service(*args, size != 80, False) == (result, rows)
        digest.update(sha256(run.encode(rows)).digest())
        sign, counts, pages = result
        totals[0] += int(sign > 0)
        totals[1] += pages
        for m, value in enumerate(counts):
            totals[2 + m] += value
        if j == 0 and t == 1:
            control, copy = service(*args, size == 80, True)
            if seed == start:
                assert service(*args, size != 80, True) == (control, copy)
            assert result[1:] == control[1:]
            digest.update(sha256(run.encode(copy)).digest())
            totals[6] += int(control[0] > 0)
            totals[7] += compare(rows, copy)
    return str(size), 4 * i + 2 * j + t, totals, digest.digest()


def collect(workers):
    data = {}
    hashes = {}
    with ProcessPoolExecutor(max_workers=workers) as pool:
        jobs = product((20, 80), range(2), range(2), range(2), range(N // 32))
        for size, index, row, digest in pool.map(batch, jobs):
            table = data.setdefault(size, [[0] * 8 for _ in range(8)])
            for j, n in enumerate(row):
                table[index][j] += n
            hashes.setdefault(size, sha256()).update(digest)
    return {
        size: dict(counts=table, digest=hashes[size].hexdigest())
        for size, table in data.items()
    }


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=2)
    if not __debug__:
        raise RuntimeError("Enable replay checks")
    reports = collect(parser.parse_args().workers)
    if FILE.exists():
        assert json.loads(FILE.read_text()) == reports
    else:
        with FILE.open("x") as f:
            print(json.dumps(reports, indent=2), file=f)
    for size, record in reports.items():
        for i, row in enumerate(record["counts"]):
            print(size, i, row, 2 * row[0] / N - 1)
