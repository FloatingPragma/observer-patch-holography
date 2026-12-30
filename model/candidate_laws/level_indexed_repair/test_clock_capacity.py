"""Audit the register limits and separate names from compact storage indices."""

from collections import deque
import gzip
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np
import pytest

from .screen import Screen


ROOT = Path(__file__).parent / "experiments" / "particle_identification" / "duration"
CASE = {
    2: ((2454, 2554), (954, 984)),
    3: ((1595, 1712), (751, 805)),
    4: ((3311, 3552), (742, 806)),
    5: ((2545, 2763), (706, 770)),
    202: ((1823, 2003), (1209, 1346)),
    "physical patch": ((2581, 2809), (454, 506)),
}


@pytest.fixture(scope="module")
def reader():
    # The standalone replay imports the native scripts by filename.
    before = sys.path.copy()
    try:
        yield run_path(str(ROOT / "ordinary.py"))
    finally:
        sys.path[:] = before


def test_block_and_joins():
    capacity = run_path(str(ROOT / "capacity.py"))
    n = 4096
    sides, boundary, segment = capacity["block"]()
    tags = dict(zip(boundary, segment, strict=True))
    assert all(tags[u] == tag for u, tag in zip(boundary, segment, strict=True))
    for k, block in enumerate(Screen(6).across.reshape(20, n, 3)):
        across = block // n != k
        local = np.where(across, n, block % n)
        assert np.array_equal(np.sort(local, axis=1), np.sort(sides, axis=1))
        for u, j in zip(*np.where(across), strict=True):
            assert tags[u] == tags[block[u, j] % n]
    assert capacity["bounds"]() == [257, n]
    assert capacity["CAP"] == (1510, 2310)
    # A single bad inequality at a worker invalidates the block.
    with pytest.raises(AssertionError):
        capacity["verify"](sides, boundary, np.zeros_like(boundary, dtype=np.int64),
                           np.arange(0, n, 257), np.zeros((n, 1), dtype=np.int64), 1510)


def test_all_observed_receipts(reader):
    raw = gzip.decompress(reader["BOOKS"].read_bytes())
    assert sha256(raw).hexdigest() == "e5dfd7da1147c7e46a3fe5957069df30173ad0fb0e94779bd25e41a1b8e87e9f"
    observed = reader["read"](raw)
    assert len(observed) == 12
    for domain, bounds in CASE.items():
        a = reader["opening"](domain, 87491, False)
        assert reader["FC"]["opening_bounds"](a) == bounds
        for seed in reader["SEEDS"]:
            for seen, (low, high) in zip(observed[domain, seed], bounds, strict=True):
                assert low <= seen <= high
    a = reader["opening"](202, 87491, False)
    b = reader["opening"]("physical patch", 87491, False)
    assert a.names == b.names and a.names[1005] == 138 and a.names[1077] == 139
    assert np.array_equal(a.hand, b.hand) and np.array_equal(a.mask, b.mask)
    assert not np.any(~a.active[:-1] & ~b.active[:-1])
    assert (sum(~a.active[:-1]), sum(~b.active[:-1])) == (26, 24)
    assert a.sink not in a.near[2010] and b.sink in b.near[2010]
    assert CASE[202][0][1] < 2 * CASE[202][1][0]
    assert CASE["physical patch"][0][0] > 5 * CASE["physical patch"][1][1]


def test_sender_payload_is_checked(reader):
    design, (_, words) = json.loads(gzip.decompress(reader["BOOKS"].read_bytes()))[0]
    a = reader["opening"](*design)
    group = reader["witnesses"](a)[0]
    book = bytearray.fromhex(words["0"])
    book[next(i for i, v in enumerate(book) if v & 7 >= 3)] ^= 8
    words["0"] = book.hex()
    with pytest.raises(AssertionError):
        reader["count"](a, words, group)


def test_physical_corners(reader):
    # The first seven subdivisions from the corner fit on a small screen.
    # Lift the fine triangles inside each incident face to their physical names.
    fc = reader["FC"]
    screen = Screen(7)
    width = 4**7

    def lift(u):
        face, h = divmod(u // 2, width)
        assert face < 5
        return 2 * (face * 4**202 + h) + u % 2

    for source, size, expected in ((0, 91302, (3205, 3456)), (276, 81285, (683, 744))):
        seen = {source: 0}
        queue = deque([source])
        while queue:
            u = queue.popleft()
            row = tuple(2 * int(v) + 1 - u % 2 for v in screen.across[u // 2])
            assert tuple(map(lift, row)) == fc["physical"]()["chart"](lift(u))
            if seen[u] < 192:
                for v in row:
                    if v not in seen and (lift(v) // 2) % 257 != 139:
                        queue.append(v)
                        seen[v] = seen[u] + 1
        assert len(seen) == size
        assert fc["complete"](source) == expected
        index = 0 if source == 0 else 1
        assert CASE["physical patch"][index][1] < expected[0]
        if source == 0:
            assert CASE[202][index][1] < expected[0]
        else:
            assert CASE[202][index][0] > expected[1]
    assert 3205 > 4 * 744


def test_collector_residues(reader):
    controls = run_path(str(ROOT / "levels.py"))
    bands = dict(controls["compare"]())
    assert bands == {
        0: ((3325, 3585), (785, 853)),
        1: ((3223, 3478), (778, 846)),
        2: ((3205, 3456), (683, 744)),
        3: ((2016, 2188), (713, 775)),
        4: ((3099, 3348), (683, 746)),
        5: ((2532, 2752), (698, 762)),
        6: ((2589, 2811), (667, 730)),
        7: ((1854, 2018), (695, 758)),
    }
    assert bands[199 % 8][0][1] < min(bands[l % 8][0][0] for l in (198, 200))


def test_same_spendable_stock(reader):
    one = run_path(str(ROOT / "one.py"))
    raw = gzip.decompress(one["FILE"].read_bytes())
    assert sha256(raw).hexdigest() == "67f9a68545ee863f9a36b0ca2c1bc98d776a08c86f3a0af467c06a16c9f30f13"
    results = one["read"](raw)
    assert results == {87491: ((8859, 3832), (3792, 274)), 87492: ((8858, 3831), (3794, 275))}
    for _, seed, reverse in one["designs"]():
        for level in (2, 3):
            a = reader["opening"](level, seed, reverse)
            b = one["single"](level, seed, reverse)
            if level == 2:
                for key in vars(a):
                    assert np.array_equal(getattr(a, key), getattr(b, key))
                assert reader["FC"]["opening_bounds"](b) == CASE[2]
                continue
            assert np.array_equal(a.stock - a.active, b.stock - b.active)
            assert np.array_equal(a.hand, b.hand) and np.array_equal(a.mask, b.mask)
            assert np.flatnonzero(b.stock[:-1:2] == 1).tolist() == [396, 653, 910, 1167]
            assert np.flatnonzero(~b.active[:-1]).tolist() == [278, 279]
            assert reader["witnesses"](a) == reader["witnesses"](b)
            for group in reader["witnesses"](a):
                assert np.array_equal(a.near[group], b.near[group])
                assert np.array_equal(a.priority[group], b.priority[group])
            bounds = reader["FC"]["opening_bounds"](b)
            assert bounds == ((8802, 8913), (3810, 3853))
            for seen, (low, high) in zip(results[seed][0], bounds, strict=True):
                assert low <= seen <= high
            assert bounds[0][0] * CASE[3][1][0] > CASE[3][0][1] * bounds[1][1]


def test_two_panels_receive_identical_early_words(reader):
    one = run_path(str(ROOT / "one.py"))

    def books(file):
        data = json.loads(gzip.decompress(file.read_bytes()))
        return {(seed, reverse): words for (level, seed, reverse), (_, words, *_) in data
                if level == 3}

    ordinary = books(reader["BOOKS"])
    single = books(one["FILE"])
    assert ordinary.keys() == single.keys() and len(single) == 4
    first, last_partial = [], []
    for key, panel in ordinary.items():
        assert panel.keys() == single[key].keys() and len(panel) == 7
        for u, encoded in panel.items():
            a = bytes.fromhex(encoded)
            b = bytes.fromhex(single[key][u])
            i = next(i for i, (x, y) in enumerate(zip(a, b)) if x != y)
            first.append(i)
            assert sum((v & 7) >= 3 for v in a[:i]) >= 334
            for book in (a, b):
                last_partial.append(max(j for j, v in enumerate(book, 1) if v >> 3 != 31))
    assert min(first) == 671 and max(last_partial) == 104


def test_restored_collector_bound(reader):
    one = run_path(str(ROOT / "one.py"))
    assert one["floor_for_all"](1280, 5) == 144
    n = 20 * 4**7
    assert one["floor_for_all"](n, (n + 256) // 257) == 40467 > 22650
    sides, boundary, tag = run_path(str(ROOT / "capacity.py"))["block"](3)
    labels = dict(zip(boundary, tag, strict=True))
    for k, block in enumerate(Screen(3).across.reshape(20, 64, 3)):
        across = block // 64 != k
        local = np.where(across, 64, block % 64)
        assert np.array_equal(np.sort(local, axis=1), np.sort(sides, axis=1))
        for u, j in zip(*np.where(across), strict=True):
            assert labels[u] == labels[block[u, j] % 64]


def test_paths_around_each_collector():
    screen = Screen(3)
    for collector, neighbours in enumerate(screen.across):
        for side, start in enumerate(neighbours):
            ends, first = set(), set()
            for corner in screen.homes[collector, [side, (side + 1) % 3]]:
                path = [collector, start]
                while True:
                    u = path[-1]
                    v, = [v for v in screen.across[u]
                          if v != path[-2] and corner in screen.homes[v]]
                    if v == collector:
                        break
                    assert v not in path
                    path.append(v)
                assert len(path) in (5, 6)
                assert all(v not in neighbours for v in path[2:-1])
                first.add(path[2])
                ends.add(path[-1])
            assert first == set(screen.across[start]) - {collector}
            assert ends == set(neighbours) - {start}
