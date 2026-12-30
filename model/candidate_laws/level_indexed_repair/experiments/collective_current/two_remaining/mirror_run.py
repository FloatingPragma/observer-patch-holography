"""Settle both panels with the actual level-indexed service and retain local pages."""

from functools import cache
import gzip
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np


HERE = Path(__file__).resolve().parent
reader = run_path(str(HERE / "mirror.py"))
FILE = reader["FILE"]
near = reader["near"]


@cache
def window(radius):
    from opening import Opening, _check_contacts

    dist = reader["region"]["region"](32590, radius)
    assert min(dist) > 3 and not reader["region"]["grid"]["protected"](202).intersection(dist)
    homes = [0, 3] + sorted(dist)
    ix = {h: i for i, h in enumerate(homes)}
    n = 2 * len(ix)
    contacts = np.full((n + 1, 3), n, dtype=np.int32)
    active = np.zeros(n + 1, dtype=bool)
    for h in homes:
        if h % 257 == 139:
            continue
        for b in (0, 1):
            u = 2 * ix[h] + b
            active[u] = True
            for k, v in enumerate(near(h)):
                if v in ix and v % 257 != 139:
                    contacts[u, k] = 2 * ix[v] + 1 - b
    _check_contacts(contacts, active, n)
    priority = np.sort(contacts, axis=1)
    priority[priority == n] = -1
    return Opening(202, 1, 0, homes, [], 3, contacts, n, active.astype(np.int32),
                   np.zeros(n + 1, np.int32), active, np.zeros(n + 1, np.uint8), priority, None)


@cache
def template(level, reverse):
    from engine import prepare

    a = prepare(5, stock=1) if level == 5 else window(32 if reverse else 28)
    index = {h: i for i, h in enumerate(a.names)}
    c = reader["chart"](level)
    for h, d in c.distance.items():
        assert a.active[2 * index[h]]
        if d < c.radius:
            assert [a.names[v // 2] for v in a.near[2 * index[h]]] == list(near(h))
    return a, index


def collect(level, seed, mode, reverse, turn=None):
    from dataclasses import replace
    from engine import Settlement, VERSION

    assert VERSION == "level_indexed_repair/0.1"
    template_opening, index = template(level, reverse)
    a = replace(template_opening, stock=template_opening.stock.copy(),
                hand=template_opening.hand.copy(), seed=seed)
    c = reader["chart"](level)
    x = c.home
    keys = sorted(c.distance)
    hand = dict(zip(keys, np.random.default_rng(seed).integers(3, size=len(keys)), strict=True))
    if turn:
        station, by = turn
        assert station != x and by in (1, 2)
        hand[station] = (hand[station] + by) % 3
    start = int(mode in ("first", "second"))
    if start:
        source = near(x)[(hand[x] + int(mode == "second")) % 3]
        hand[x] = (hand[x] + 2) % 3
        amount = 1
    else:
        source = x
        amount = 3 if mode == "three" else 2
    if mode in ("two", "three"):
        for v in near(x):
            hand[v] = near(v).index(x)

    def ix(u):
        return 2 * index[u // 2] + u % 2

    for h in keys:
        low, high = ix(c.sparse(h)), ix(c.busy(h))
        a.hand[low] = hand[h]
        a.hand[high] = (c.offset[h] - hand[h] + 1 + int(h == x and mode == "shift")) % 3
        if c.distance[h] % 2 == start:
            add = amount if h == source else 0
            a.stock[low] += add
            a.stock[high] += 3 - add
    # In a pair the sparse lane starts first. In a single it starts second.
    bank = Settlement(a)
    cuts = {}
    for step in (c.end - start, c.end - start + 1):
        bank.advance(limit=step if not cuts else 1, reverse=reverse)
        assert not bank.settled
        which = "high" if (step == c.end - start) == bool(start) else "low"
        group = c.busy if which == "high" else c.sparse
        cuts[which] = [bank.words(ix(group(h))).tobytes().hex() for h in c.inside]
    bank.advance(reverse=reverse)
    assert bank.settled
    for name, group in (("low", c.sparse), ("high", c.busy)):
        for h, word in zip(c.inside, cuts[name], strict=True):
            assert bank.words(ix(group(h))).tobytes().startswith(bytes.fromhex(word))
    return bank.fingerprint(), cuts


def replay(extra=False):
    for level, seed, modes, turn in reader["design"](extra):
        group = {}
        for mode in modes:
            first, cuts = collect(level, seed, mode, False, turn)
            other, check = collect(level, seed, mode, True, turn)
            assert cuts == check
            if level == 5:
                assert first == other
            group[mode] = [first, other, cuts]
        print(level, seed, turn, flush=True)
        yield [level, seed, group]


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Run with assertions. Use --record only on first acquisition.")
    sys.path.insert(0, str(HERE.parents[2]))
    for extra, output in enumerate((FILE, reader["EXTRA"])):
        if sys.argv[1:] and output.exists():
            continue
        raw = json.dumps(list(replay(extra)), sort_keys=True, separators=(",", ":")).encode()
        if sys.argv[1:]:
            with output.open("xb") as f:
                f.write(gzip.compress(raw, mtime=0))
        assert gzip.decompress(output.read_bytes()) == raw
        print(output.name, sha256(raw).hexdigest())
