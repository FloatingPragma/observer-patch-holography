"""Prospective test on every home of Level 6 with the ordinary native service."""

import gzip
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np


HERE = Path(__file__).resolve().parent
proof = run_path(str(HERE / "exterior.py"))
runs = proof["test"]["runs"]
from engine import Settlement
from opening import Opening, _check_contacts, _sources
from screen import Screen


ARCHIVE = HERE / "whole.json.gz"
DESIGNS = (("original", 7108), ("original", 7122), ("original", 7134),
           ("through", 7134), ("spare", 7134))


def complete(level, seed):
    """Extend the complete opening recipe to one further subdivision."""
    screen = Screen(level)
    n = screen.n_homes
    sources = _sources(level, 1, n)
    bea = 2 * int(screen.across[0, 1]) + 1
    live = np.arange(n) % 257 != 139
    live[[0, bea // 2, *(u // 2 for u in sources)]] = True
    assert not live.all()
    active = np.r_[live.repeat(2), False]
    near = np.full((2 * n + 1, 3), 2 * n, np.int32)
    near[:2*n:2] = 2 * screen.across + 1
    near[1:2*n:2] = 2 * screen.across
    near[~active[near]] = 2 * n
    _check_contacts(near, active, 2 * n)
    priority = np.sort(near, axis=1)
    priority[~active] = -1
    priority[priority == 2 * n] = -1
    hand = np.random.default_rng(seed).integers(3, size=2 * n + 1, dtype=np.int32)
    mask = np.zeros(2 * n + 1, np.uint8)
    mask[sources] = [1, 2, 4, 8, 16]
    return Opening(level, 1, seed, list(range(n)), sources, bea, near, 2 * n,
                   4 * active.astype(np.int32), hand, active, mask, priority, None)


def prepare(case, skip):
    cut = runs["opening"](case, skip, False)
    first = (case, skip) == DESIGNS[0]
    a = complete(6, 32001 if first else 92177)
    fixed = np.zeros(cut.sink + 1, bool)
    fixed[sorted(set(runs["sites"](cut)) - {7122})] = True
    for _ in range(12):
        fixed |= cut.active & fixed[cut.near].any(axis=1)
    ids = np.flatnonzero(fixed)
    assert len(ids) == 400
    if first:
        assert np.array_equal(a.hand[ids], cut.hand[ids])
    else:
        a.hand[ids] = cut.hand[ids]
        a.stock[7129] = cut.stock[7129]
    return a


def capture(a, reverse):
    bank = Settlement(a).advance(reverse=reverse)
    assert bank.settled
    return (bank.fingerprint(), len(bank.tape),
            {str(u): bank.words(u)[:900].tobytes().hex() for u in runs["sites"](a)})


def acquire():
    for design in DESIGNS:
        a = prepare(*design)
        sample = capture(a, False)
        assert capture(a, True) == sample
        print(design, sample[1], flush=True)
        yield design, sample


def compare(raw):
    observed = {}
    cut = gzip.decompress(runs["ARCHIVE"].read_bytes())
    reports, needs = proof["test"]["check"](cut)
    reference = {key: words for key, _, words in runs["unpack"](cut)}
    for (design, (digest, size, words)), expected in zip(json.loads(raw), DESIGNS, strict=True):
        assert tuple(design) == expected and len(bytes.fromhex(digest)) == 32
        assert 0 < size <= 1_000_000_000
        key = (*expected, False)
        full = {int(u): bytes.fromhex(book) for u, book in words.items()}
        a = prepare(*design)
        assert sorted(full) == runs["sites"](a)
        assert all(len(book) == 900 for book in full.values())
        cut_a = runs["opening"](*key)
        for u, stop in needs[key].items():
            if stop:
                assert np.array_equal(a.near[u], cut_a.near[u])
                assert np.array_equal(a.priority[u], cut_a.priority[u])
                assert a.stock[u] == cut_a.stock[u]
                old = reference[key][u][:stop]
                assert bytes(x & 7 for x in full[u][:stop]) == bytes(x & 7 for x in old)
        # Re-read both originals on the whole sphere, including the actual marks.
        result, use, *_ = proof["test"]["observe"](a, full)
        assert result == reports[key] and use == needs[key]
        observed[expected] = result
    return observed


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"], ["--read"]):
        raise SystemExit("Use assertions and --read, no arguments to replay or --record once.")
    if "--read" not in sys.argv:
        raw = json.dumps(list(acquire()), separators=(",", ":")).encode()
        if "--record" in sys.argv:
            with ARCHIVE.open("xb") as f:
                f.write(gzip.compress(raw, mtime=0))
        assert gzip.decompress(ARCHIVE.read_bytes()) == raw
    raw = gzip.decompress(ARCHIVE.read_bytes())
    print(sha256(raw).hexdigest(), compare(raw))
