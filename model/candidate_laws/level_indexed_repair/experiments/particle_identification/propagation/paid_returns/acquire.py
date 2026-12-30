"""Ordinary paid-return experiments. The reader needs no native library."""

from dataclasses import replace
from functools import cache
import gzip
from hashlib import sha256
import json
from pathlib import Path
import sys

import numpy as np


HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[3]))
from engine import Settlement, VERSION
from opening import Opening, _check_contacts, prepare
from screen import Screen

ARCHIVE = HERE / "returns.json.gz"
SEED = 32001
# Each route starts at a payer. The credits date the receivers' prior offers.
ROUTES = {
    1169: ([1032, 1121, 1126, 1123, 1076, 1083, 1086, 1085],
           [1022, 1021, 1023, 1018, 1007, 996, 971, 964], [1174]),
    7133: ([7108, 7111, 7104, 6945, 2752, 2759],
           [411, 417, 417, 411, 415, 408], [7122, 7134]),
    5995: ([5972, 5975, 5968, 6057, 6120],
           [177, 177, 173, 177, 172], [6010]),
}


@cache
def across_tile():
    return Screen(6).across[:4**6].copy()


def window(reverse, seed=SEED):
    """First 4**6 homes of original face zero. Cut sides absorb."""
    n = 4**6
    across = across_tile()
    active = np.r_[np.repeat(np.arange(n) % 257 != 139, 2), False]
    near = np.full((2 * n + 1, 3), 2 * n, np.int32)
    for lane in (0, 1):
        near[lane:2*n:2] = np.minimum(2 * n, 2 * across + 1 - lane)
    near[~active[near]] = 2 * n
    _check_contacts(near, active, 2 * n)
    priority = np.sort(near, axis=1)
    priority[~active] = -1
    priority[priority == 2 * n] = -1
    if reverse:
        priority = np.sort(priority, axis=1)[:, ::-1].copy()
    hand = np.random.default_rng(seed).integers(3, size=2 * n + 1, dtype=np.int32)
    return Opening(202, 1, seed, list(range(n)), [], 7, near, 2 * n,
                   4 * active.astype(np.int32), hand, active,
                   np.zeros(2 * n + 1, np.uint8), priority, None)


def opening(source, skip, reverse, mute):
    if source == 1169:
        a = prepare(3, seed=SEED, reverse_priority=reverse)
        if mute:
            a = replace(a, mask=np.zeros_like(a.mask))
    else:
        assert not mute
        a = window(reverse)
    hand = a.hand.copy()
    hand[source] = (list(a.near[source]).index(skip) + 1) % 3
    assert (hand[source] == a.hand[source]) == (skip == ROUTES[source][0][0])
    return replace(a, hand=hand)


def designs():
    for source, (path, _, others) in ROUTES.items():
        for reverse in (False, True):
            for mute in ((False, True) if source == 1169 else (False,)):
                for skip in [path[0], *others]:
                    yield source, skip, reverse, mute


def recipients(a, path):
    return sorted({int(w) for v in path for w in [v, *a.near[v]]})


def capture(design, reverse_work):
    source = design[0]
    a = opening(*design)
    bank = Settlement(a).advance(reverse=reverse_work)
    assert bank.settled
    path, credits, _ = ROUTES[source]
    sites = recipients(a, path)
    assert a.sink not in sites and source in sites
    stop = 2 * max(credits) + 90
    return bank.fingerprint(), {str(u): bank.words(u)[:stop].tobytes().hex() for u in sites}


def acquire():
    assert VERSION == "level_indexed_repair/0.1"
    for design in designs():
        sample = capture(design, False)
        assert capture(design, True) == sample
        yield design, sample


def unpack(raw):
    for (design, (digest, words)), expected in zip(json.loads(raw), designs(), strict=True):
        assert tuple(design) == expected and len(bytes.fromhex(digest)) == 32
        a = opening(*design)
        path, limits, _ = ROUTES[design[0]]
        books = {int(k): bytes.fromhex(v) for k, v in words.items()}
        assert sorted(books) == recipients(a, path)
        assert all(len(b) == 2 * max(limits) + 90 for b in books.values())
        yield expected, a, books


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Use assertions and --record once, no arguments to replay.")
    raw = json.dumps(list(acquire()), separators=(",", ":")).encode()
    if "--record" in sys.argv:
        with ARCHIVE.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(ARCHIVE.read_bytes()) == raw
    print(len(list(unpack(raw))), sha256(raw).hexdigest())
