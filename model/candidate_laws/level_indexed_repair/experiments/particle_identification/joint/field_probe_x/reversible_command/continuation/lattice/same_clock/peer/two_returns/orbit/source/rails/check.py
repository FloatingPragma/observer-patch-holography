"""Two live swaps on the measured split alphabet. Use python3 -IB check.py."""

from collections import Counter
from dataclasses import replace
from hashlib import sha256
from itertools import pairwise, product
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
LAW = next(p for p in HERE.parents if (p / "service.c").exists())
sys.path.insert(0, str(LAW))


# For each input, paths to output zero and one. One shutter per path.
FIRST = (
    ((1873, 1896, 1833, 2000), (1873, 1878, 1875, 1964)),
    ((1960, 2025, 2000), (1960, 1967, 1964)),
)
OPEN_BRIDGES = (
    (2000, 2007, 2002, 2013, 2014, 2011, 1994, 2037),
    (1964, 1977, 1982, 1979, 1972, 2019, 2040),
)
OPEN_SECOND = (
    ((2037, 2038, 2035), (2037, 2042, 2027)),
    ((2040, 2047, 2044, 2035), (2040, 2029, 2030, 2027)),
)
OPEN_OUT = ((2035, 1940), (2027, 2004))
QUIET_BRIDGES = (
    (2000, 2007, 2004, 2027, 2042, 2047, 2040),
    (1964, 1977, 1954, 1959, 1956, 1981, 1970, 1975),
)
QUIET_SECOND = (
    ((2040, 2029, 1962, 1979), (2040, 2019, 2022, 2017)),
    ((1975, 1972, 1979), (1975, 1968, 2017)),
)
QUIET_OUT = ((1979, 1982), (2017, 1928))
OPEN = OPEN_BRIDGES, OPEN_SECOND, OPEN_OUT
QUIET = QUIET_BRIDGES, QUIET_SECOND, QUIET_OUT
OFFSETS = (0, 512)
SOURCE = (1873, 1960, 2385, 2472)
MID = (2007, 1977, 2519, 2489)
T = {1: 5, 5: 6, 6: 2, 2: 1, 7: 7}


def encode(v):
    a, b, c = ((v >> k) & 1 for k in range(3))
    return a, b, c, (1 if v == 7 else 1 - c)


def layout(mesh, v, paths):
    bridges, second, out = paths
    stock, hand, mask = map(np.zeros_like, (mesh.stock, mesh.hand, mesh.mask))
    destinations = {}
    for shift in OFFSETS:
        for stage in FIRST, second:
            for left, right in stage:
                assert left[0] == right[0]
                stock[shift + left[0]] = 3 if stage == FIRST else 2
                for path in left, right:
                    stock[shift + path[1]] = 2
                    for u in path[2:-1]:
                        stock[shift + u] = 1
        for path in bridges:
            for u in path[1:-1]:
                stock[shift + u] = 1
        for paths in (*FIRST, bridges, *second, out):
            for path in paths:
                for u, w in pairwise(path):
                    destinations.setdefault(shift + u, []).append(shift + w)
    assert len(destinations) == 62
    for u, targets in destinations.items():
        doors = mesh.near[u].tolist()
        (hand[u],) = (
            k
            for k in range(3)
            if {doors[(k + i) % 3] for i in range(len(targets))} == set(targets)
        )
    for u, bit in zip(SOURCE, encode(v), strict=True):
        mask[u] = (3, 7)[bit]
    return replace(mesh, stock=stock, hand=hand, mask=mask, sources=list(SOURCE))


def permissions(stage, swap):
    # Crossed paths send a blank on straight. Straight paths do so on swap.
    shutters = [[] for _ in range(2)]
    for i, row in enumerate(stage):
        for j, path in enumerate(row):
            shutters[int(i ^ j == swap)].append(path[1])
    yield from shutters[0]
    for left, _ in stage:
        yield left[0]
        yield left[0]
    yield from shutters[1]
    for row in stage:
        for path in row:
            yield from path[2:-1]


def program(paths, first, second):
    bridges, stage_two, out = paths
    for stage, choice, lines in ((FIRST, first, bridges), (stage_two, second, out)):
        for shift, switch in zip(OFFSETS, choice, strict=True):
            for u in permissions(stage, switch):
                yield shift + u
        for shift in OFFSETS:
            for path in lines:
                for u in path[:-1]:
                    yield shift + u


def read(b, sites):
    signs = []
    for u in sites:
        first = int(b.words(u)[0])
        assert 3 <= first % 8 <= 5
        signs.append((3, 7).index(first // 8))
    return tuple(signs)


def shoot(a, paths, end, first, second, reverse):
    from detector import Bank
    from engine import Settlement

    device = Bank(a, track=True)
    for u in program(paths, first, second):
        device.service(u)
    assert not device.grants.any()
    b = Settlement.after_device(a, device)
    assert b.debit.sum() == b.credit.sum() == 70
    prefix = b.sent.tobytes()
    assert all(b.credit[u] == 1 for u in MID + end)
    b.advance(reverse=reverse)
    assert b.settled and b.debit.sum() == b.credit.sum() == 192
    return b, prefix


def flip(bits, choice):
    x, y = bits[:2], bits[2:]
    return (x[::-1] if choice[0] else x) + (y[::-1] if choice[1] else y)


PASS, H, X = (0, 0), (1, 1), (1, 0)


def check(mesh, paths):
    end = tuple(pair[1] + shift for shift in OFFSETS for pair in paths[-1])
    digest = sha256()
    fixed, books = {}, {}
    for v in T:
        a = layout(mesh, v, paths)
        assert a.stock.sum() == 82
        initial = encode(v)
        assert flip(initial, H) == encode(T[T[v]])
        for first, second in [*product((PASS, H), repeat=2), (X, PASS), (X, X)]:
            b, prefix = shoot(a, paths, end, first, second, False)
            other, _ = shoot(a, paths, end, first, second, True)
            assert np.array_equal(b.tape, other.tape)
            digest.update(b.tape)
            # The local order of shutter issues relative to receipts may change.
            for name, data in (
                ("mounted", prefix),
                ("settled", b.sent.tobytes()),
                ("outlet doors", tuple(bytes(b.words(u) % 8) for u in MID + end)),
            ):
                assert fixed.setdefault(name, data) == data
            middle = flip(initial, first)
            assert read(b, MID) == middle
            assert read(b, end) == flip(middle, second)
            books[v, first, second] = tuple(bytes(b.words(u)) for u in end)
            if paths == QUIET:
                assert all(b.credit[u] == 1 and not b.debit[u] for u in end)
                for u, bit in zip(end, read(b, end), strict=True):
                    stamp = 0 if bit else (1 << 32) | (u + 1)
                    assert b.page[u].tolist() == [stamp] + [0] * 9
                    assert not b.known[u].any()
            else:
                # The extra message reaches 2004 from the first bridge.
                slot = int(b.words(2004)[1]) % 8 - 3
                assert 0 <= slot < 3 and b.priority[2004, slot] == 2011
                assert int(b.words(2004)[1]) // 8 == (3, 7)[middle[0]]
        if paths == QUIET:
            assert books[v, PASS, PASS] == books[v, H, H] == books[v, X, X]
            assert books[v, PASS, H] == books[v, H, PASS]
            if v != 7:
                assert books[v, X, PASS][:2] == books[v, H, PASS][:2]
                assert books[v, X, PASS][2:] != books[v, H, PASS][2:]
        elif v != 7:
            assert books[v, PASS, PASS][1][1] != books[v, H, H][1][1]
    if paths == QUIET:
        panel = (1, 2, 7)
        counts, previous = [], None
        for x, y in ((PASS, PASS), (H, PASS), (H, H)):
            sample = [books[v, x, y] for v in panel]
            pair = Counter(b[:2] for b in sample)
            assert previous is None or previous == pair
            previous = pair
            assert [b[0][0] // 8 == b[1][0] // 8 for b in sample] == [
                False,
                False,
                True,
            ]
            counts.append(sum(b[2][0] // 8 == 7 for b in sample))
        assert counts == [1, 3, 1]
    expected = {
        OPEN: "ebff2f73971fe29090dd400fcaaa4206ef8a11ddeb04a82c4e341b88e2107119",
        QUIET: "b1c05a2466631d097ce79318002380c33c6d9ed2f9bf30a5085aa86e4919f975",
    }
    assert digest.hexdigest() == expected[paths]
    print(end, len(books), digest.hexdigest())
    for x, y in ((PASS, PASS), (H, PASS), (H, H)):
        print(x, y, [book.hex() for book in books[1, x, y]])
    return books


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    from opening import prepare

    mesh = prepare(4, stock=1)
    check(mesh, OPEN)
    check(mesh, QUIET)
