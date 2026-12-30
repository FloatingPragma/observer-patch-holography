"""Two observer groups count receipts from ordinary opening to settlement."""

from dataclasses import replace
from hashlib import sha256
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np


HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[2]))
from engine import Settlement, VERSION
from opening import prepare, _geometry, _check_contacts

FC = run_path(str(HERE / "forecast.py"))
BOOKS = HERE / "ordinary.json.gz"
SEEDS = (87491, 87492)
DOMAINS = (2, 3, 4, 5, 202, "physical patch")


def opening(domain, seed, reverse):
    if domain != "physical patch":
        return prepare(domain, seed=seed, reverse_priority=reverse)
    a = prepare(202, seed=seed, reverse_priority=reverse)
    names, across = _geometry(202)
    index = {name: j for j, name in enumerate(names)}
    physical = FC["physical"]()
    for i, h in enumerate(names):
        row = tuple(index.get(v // 2, len(names)) for v in physical["chart"](2 * h))
        assert tuple(across[i]) == row
    active = np.r_[np.repeat([not physical["drain"](h) for h in names], 2), False]
    assert active[a.sources].all() and active[[0, a.bea]].all()
    near = np.full_like(a.near, a.sink)
    for lane in (0, 1):
        near[lane:a.sink:2] = np.minimum(a.sink, 2 * across + (1 - lane))
    near[~active[near]] = a.sink
    priority = np.sort(near, axis=1)
    priority[~active] = -1
    priority[priority == a.sink] = -1
    if reverse:
        priority = np.sort(priority, axis=1)[:, ::-1].copy()
    _check_contacts(near, active, a.sink)
    return replace(a, near=near, active=active, stock=active.astype(np.int32) * 4,
                   priority=priority)


def witnesses(a):
    groups = []
    for h in (0, 138):
        u = 2 * a.names.index(h)
        senders = [int(v) for v in a.near[u] if v != a.sink]
        groups.append([u, *senders])
    assert set(groups[0]).isdisjoint(groups[1])
    return groups


def designs():
    for domain in DOMAINS:
        for seed in SEEDS:
            for reverse in (False, True):
                yield domain, seed, reverse


def capture(a, reverse_work):
    bank = Settlement(a).advance(reverse=reverse_work)
    assert bank.settled
    words = {str(u): bank.words(u).tobytes().hex() for group in witnesses(a) for u in group}
    return bank.fingerprint(), words


def acquire():
    assert VERSION == "level_indexed_repair/0.1"
    for design in designs():
        a = opening(*design)
        first = capture(a, False)
        assert capture(a, True) == first
        yield design, first


def count(a, words, group):
    """Match the two original payload streams on each incoming contact."""
    target, *payers = group
    book = bytes.fromhex(words[str(target)])
    assert all((v & 7) < 6 for v in book)
    ticks = sum((v & 7) >= 3 for v in book)
    total = 0
    for v in payers:
        slot = 3 + a.priority[target].tolist().index(v)
        side = a.near[v].tolist().index(target)
        sent = [k >> 3 for k in bytes.fromhex(words[str(v)]) if k & 7 == side]
        received = [k >> 3 for k in book if k & 7 == slot]
        assert sent == received
        total += len(sent)
    assert ticks == total
    return ticks


def read(raw):
    readings = {}
    for (design, (digest, words)), expected in zip(json.loads(raw), designs(), strict=True):
        assert tuple(design) == expected and len(bytes.fromhex(digest)) == 32
        a = opening(*design)
        groups = witnesses(a)
        assert set(words) == {str(u) for group in groups for u in group}
        pair = tuple(count(a, words, group) for group in groups)
        original = readings.setdefault(expected[:2], pair)
        assert original == pair
    return readings


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"], ["--read"]):
        raise SystemExit("Use assertions and --read, no arguments for a replay or --record once.")
    if "--read" not in sys.argv:
        data = json.dumps(list(acquire()), separators=(",", ":")).encode()
        if "--record" in sys.argv:
            with BOOKS.open("xb") as f:
                f.write(gzip.compress(data, mtime=0))
        assert data == gzip.decompress(BOOKS.read_bytes())
    raw = gzip.decompress(BOOKS.read_bytes())
    print(sha256(raw).hexdigest())
    for key, counts in read(raw).items():
        print(key, counts)
