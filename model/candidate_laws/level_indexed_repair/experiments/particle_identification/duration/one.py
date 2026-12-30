"""A change of the collector roster on the existing level-indexed kernel."""

from dataclasses import replace
from hashlib import sha256
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np


HERE = Path(__file__).resolve().parent
ordinary = run_path(str(HERE / "ordinary.py"))
from opening import prepare, _geometry, _check_contacts

FILE = HERE / "one.json.gz"


def single(level, seed, reverse):
    assert 2 <= level <= 5
    a = prepare(level, seed=seed, reverse_priority=reverse)
    assert a.names[139] == 139 and not a.active[278]
    _, across = _geometry(level)
    active = np.ones_like(a.active)
    active[[278, 279, -1]] = False
    near = np.full_like(a.near, a.sink)
    for lane in (0, 1):
        near[lane:a.sink:2] = 2 * across + (1 - lane)
    near[~active[near]] = a.sink
    priority = np.sort(near, axis=1)
    priority[~active] = -1
    priority[priority == a.sink] = -1
    if reverse:
        priority = np.sort(priority, axis=1)[:, ::-1].copy()
    _check_contacts(near, active, a.sink)
    # Each former collector receives only the one unit that cannot be spent.
    stock = a.stock + (active & ~a.active).astype(np.int32)
    assert np.array_equal(stock - active, a.stock - a.active)
    return replace(a, near=near, active=active, stock=stock,
                   priority=priority)


def correction():
    """One restored home per block at most. Check every possible position."""
    sides, boundary, tag = run_path(str(HERE / "capacity.py"))["block"](3)
    edges = np.array([12, 7, 5, 4], dtype=np.int64)[tag]
    target = np.full((64, 64), -3, dtype=np.int64)
    np.fill_diagonal(target, 6)
    # Column j is the correction when only home j had no opening surplus.
    cost = target.copy()
    np.add.at(cost, boundary, edges[:, None])
    values = np.zeros((65, 64), dtype=np.int64)
    for _ in range(32):
        values[:64] = np.maximum(0, (cost + values[sides].sum(axis=1) + 2) // 3)
    assert values.max() <= 12 and values.min() >= 0 and not values[64].any()
    assert np.all(values[boundary] <= edges[:, None])
    assert np.all(3 * values[:64] - values[sides].sum(axis=1) >= cost)
    # With no restoration, use any column since the required diagonal drops.
    return 12


def floor_for_all(homes, collectors):
    return (homes - 3 * collectors + 2 + 7) // 8 - correction() - 3


def designs():
    for seed in ordinary["SEEDS"]:
        for reverse in (False, True):
            yield 3, seed, reverse


def capture(a, reverse_work):
    bank = ordinary["Settlement"](a).advance(reverse=reverse_work)
    assert bank.settled
    words = {str(u): bank.words(u).tobytes().hex()
             for group in ordinary["witnesses"](a) for u in group}
    lowest = min((int(np.count_nonzero((bank.words(u) & 7) >= 3)), int(u))
                 for u in np.flatnonzero(a.active))
    return bank.fingerprint(), words, lowest


def acquire():
    assert ordinary["VERSION"] == "level_indexed_repair/0.1"
    for design in designs():
        a = single(*design)
        first = capture(a, False)
        assert capture(a, True) == first
        yield design, first


def read(raw):
    readings = {}
    for (design, (digest, words, lowest)), expected in zip(json.loads(raw), designs(), strict=True):
        assert tuple(design) == expected and len(bytes.fromhex(digest)) == 32
        a = single(*design)
        groups = ordinary["witnesses"](a)
        assert set(words) == {str(u) for group in groups for u in group}
        pair = tuple(ordinary["count"](a, words, group) for group in groups)
        assert a.active[lowest[1]] and floor_for_all(1280, 5) <= lowest[0] <= min(pair)
        observation = (pair, tuple(lowest))
        assert readings.setdefault(design[1], observation) == observation
    return readings


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"], ["--read"]):
        raise SystemExit("Use assertions and --read, no arguments for a replay or --record once.")
    if "--read" not in sys.argv:
        data = json.dumps(list(acquire()), separators=(",", ":")).encode()
        if "--record" in sys.argv:
            with FILE.open("xb") as f:
                f.write(gzip.compress(data, mtime=0))
        assert data == gzip.decompress(FILE.read_bytes())
    raw = gzip.decompress(FILE.read_bytes())
    print(sha256(raw).hexdigest())
    print(read(raw))
