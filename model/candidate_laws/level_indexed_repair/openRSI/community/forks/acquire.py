"""Reacquire the signed books of the twelve- and thirteen-worker releases."""

from dataclasses import replace
import gzip
from hashlib import sha256
import json
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[2]))
from engine import Settlement  # noqa: E402
from opening import prepare  # noqa: E402


def setup(extended, reverse):
    p = prepare(2, seed=1492, reverse_priority=reverse)
    sites = [38, 37, 35, 33, 56, 100, 0, 7, 96, 129, 64, 134]
    sites += ([1] if extended else []) + [45, 46, 43, 58]
    assert p.active[sites].all() and p.bea == 7
    # Trim the unused suffix as in the twelve-worker survey.
    sink = 136
    near = np.full((sink + 1, 3), sink, dtype=np.int32)
    incoming = np.full_like(near, -1)
    active = np.zeros(sink + 1, dtype=bool)
    active[sites] = True
    for u in sites:
        near[u] = [v if v in sites else sink for v in p.near[u]]
        peers = [int(v) for v in p.priority[u] if v in sites]
        incoming[u, : len(peers)] = peers
    stock = active.astype(np.int32)
    stock[58] += 14000000
    a = replace(
        p,
        names=p.names[: sink // 2],
        sink=sink,
        near=near,
        priority=incoming,
        active=active,
        hand=p.hand[: sink + 1].copy(),
        stock=stock,
        sources=[58],
        mask=np.zeros_like(stock, dtype=np.uint8),
    )
    return a, sites


def collect():
    rows = []
    for extended in (True, False):
        for reverse in (False, True):
            a, ids = setup(extended, reverse)
            b = Settlement(a).advance()
            assert b.settled and (b.stock[ids] == 1).all() and b.stock[136] == 14000000
            other = Settlement(a).advance(reverse=True)
            assert other.settled and np.array_equal(b.tape, other.tape)
            rows.append(
                dict(
                    extended=extended,
                    reverse=reverse,
                    sites=ids,
                    doors=a.near[ids].tolist(),
                    incoming=a.priority[ids].tolist(),
                    first=a.hand[ids].tolist(),
                    stock=a.stock[ids].tolist(),
                    words=[b.words(i).tobytes().hex() for i in ids[:-4]],
                    feeder=[sha256(b.words(i).tobytes()).hexdigest() for i in ids[-4:]],
                )
            )
            print(extended, reverse, int(b.sent[45, 2]), b.tape.size, flush=True)
    return json.dumps(rows, separators=(",", ":"), sort_keys=True).encode()


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit(
            "Enable assertions. Use --record only for initial acquisition."
        )
    data = collect()
    path = HERE / "doors.gz"
    if sys.argv[1:]:
        with path.open("xb") as out:
            out.write(gzip.compress(data, compresslevel=6, mtime=0))
    assert gzip.decompress(path.read_bytes()) == data
    print(sha256(data).hexdigest())
