"""Two independently switchable native signalling channels on the complete sphere."""

from collections import Counter
from dataclasses import replace
from functools import cache
import gzip
import json
from pathlib import Path
import sys
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from sphere202 import front_opening, distances, peers, Settlement
from continuation import reserve, advance_reserved

SOURCE = 2035
PATHS = {
    1: [2035, 2038],
    2: [2035, 2038, 2037],
    3: [2035, 1940, 1943, 1938],
    4: [2035, 2038, 2037, 1994, 2011],
    5: [2035, 1940, 1943, 1938, 1581, 1592],
}
assert peers(2038).index(2037) == (peers(2038).index(SOURCE) + 1) % 3


@cache
def apparatus(radius, depth):
    mesh, loc = front_opening(radius)
    dist = distances(radius)
    path = PATHS[depth]
    target = path[-1]
    funding = np.where(mesh.active, 4 - (np.arange(mesh.sink + 1) % 2) * 3, 0).astype(
        np.int32
    )
    hand = np.zeros_like(mesh.hand)
    upstream = min(v for v in peers(SOURCE) if v not in path)
    funding[loc(upstream)] = 3
    hand[loc(upstream)] = (peers(upstream).index(SOURCE) + 1) % 3
    for u, v in zip(path, path[1:]):
        hand[loc(u)] = (peers(u).index(v) + 1) % 3
    hand[loc(target)] = (peers(target).index(path[-2]) + 1) % 3
    return replace(mesh, stock=funding, hand=hand), loc, dist


def dump(bank, loc, dist, radius):
    homes = {h for h, d in dist.items() if d <= radius}
    return {
        str(2 * h + lane): bank.words(loc(2 * h + lane)).tobytes().hex()
        for h in homes
        for lane in range(2)
    }


def run(radius, depth, fill, echo, source_bit, reply_bit):
    mesh, loc, dist = apparatus(radius, depth)
    path = PATHS[depth]
    a, b = loc(SOURCE), loc(path[-1])
    bank = Settlement(mesh).advance(limit=1)
    start = bank.words(a).tolist()
    assert len(start) == 2 and bank.credit[a] == 2 and bank.debit[a] == 0
    extras = Counter({a: 1})
    if depth == 2:
        extras[b] += 1
    bank = reserve(bank, extras)
    if source_bit:
        bank.mask[a] |= 1
    advance_reserved(bank, {a: 1} if fill else {}, limit=depth)
    assert (int(bank.words(b)[-1]) & 7) >= 3
    activation = dict(
        aEntry=len(start),
        aCredit=2,
        bEntry=len(bank.words(b)),
        bCredit=int(bank.credit[b]),
    )
    if depth == 2:
        if reply_bit:
            bank.mask[b] |= 2
        advance_reserved(bank, {b: 1} if echo else {}, limit=6)
    else:
        advance_reserved(bank, limit=4)
    stop = 1 + depth + (6 if depth == 2 else 4)
    safe = 15 - stop
    return dict(
        activation=activation,
        words=dump(bank, loc, dist, safe),
        endWork=stop,
        readRadius=safe,
    )


def acquire():
    trials = {}
    for depth in PATHS:
        for fill in (0, 1):
            for echo in range(2) if depth == 2 else (0,):
                for marks in (
                    ((0, 0), (1, 0), (0, 1), (1, 1)) if depth == 2 else ((0, 0), (1, 0))
                ):
                    k = f"{depth}-{fill}-{echo}-{marks[0]}-{marks[1]}"
                    primary = run(16, depth, fill, echo, *marks)
                    assert primary == run(17, depth, fill, echo, *marks)
                    trials[k] = primary
    regs = {int(u) for v in trials.values() for u in v["words"]}
    return dict(paths=PATHS, trials=trials, rosters={u: peers(u) for u in sorted(regs)})


if __name__ == "__main__":
    result = json.dumps(acquire(), sort_keys=True, separators=(",", ":")).encode()
    archive = HERE / "books.json.gz"
    if sys.argv[1:] == ["--write"]:
        archive.write_bytes(gzip.compress(result, mtime=0))
    else:
        assert gzip.decompress(archive.read_bytes()) == result
    print("Verified complete-Level-202 causal collars and native detector notebooks.")
