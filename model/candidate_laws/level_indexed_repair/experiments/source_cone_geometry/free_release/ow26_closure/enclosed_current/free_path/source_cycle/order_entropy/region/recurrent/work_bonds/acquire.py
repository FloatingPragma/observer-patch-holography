"""Draw independent Wilson preparations, then take five native last-issue readings."""

from dataclasses import replace
import gzip
from hashlib import sha256
import json
from pathlib import Path
from random import Random
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE.parents[3] / "acquire.py"))["LAB"]
BUYERS = (1, 2, 4, 6, 9)
SEED = 20261230
TRIALS = 2048


def wilson(doors, homes, sink, rng):
    # The last exit along a random walk, followed from its start, is its
    # chronological loop erasure. Install that path when it first hits the tree.
    tree = bytearray(len(doors))
    tree[sink] = 1
    pointer = bytearray(len(doors))
    for start in homes:
        if tree[start]:
            continue
        v = start
        while not tree[v]:
            side = rng.randrange(3)
            pointer[v] = side
            v = doors[v][side]
        v = start
        while not tree[v]:
            tree[v] = 1
            v = doors[v][pointer[v]]
    return pointer


def setup():
    mesh = LAB["prepare"](202, seed=1477)
    frozen = json.loads(
        gzip.decompress(
            (HERE.parents[4] / "work_range/limit/witness.json.gz").read_bytes()
        )
    )["levels"]["202"]
    homes = list(map(int, np.flatnonzero(mesh.active)))
    assert homes == frozen["names"] and mesh.sink == frozen["sink"]
    names = homes + [mesh.sink]
    doors = list(map(tuple, mesh.near.tolist()))
    assert all(
        doors[u] == tuple(names[j] for j in row)
        for u, row in zip(homes, frozen["near"], strict=True)
    )
    assert all(v == mesh.sink or u in doors[v] for u in homes for v in doors[u])
    assert set(doors[1]) == {2, 4, 6} and 9 in doors[2]
    observed = sorted(
        set(BUYERS) | {v for u in BUYERS for v in doors[u] if v != mesh.sink}
    )
    return mesh, homes, doors, observed


def sample(mesh, homes, doors, observed, rng, buyers=BUYERS):
    pointer = wilson(doors, homes, mesh.sink, rng)
    hand = (np.frombuffer(pointer, dtype=np.uint8).astype(np.int32) + 1) % 3
    rig = replace(
        mesh,
        hand=hand,
        stock=mesh.active.astype(np.int32),
        mask=np.zeros_like(mesh.mask),
    )
    bare = LAB["Settlement"](rig).advance()
    assert bare.settled and not bare.credit.any() and not bare.debit.any()
    funds = dict.fromkeys(buyers, 1)
    after = LAB["reserve"](bare, funds)
    LAB["advance_reserved"](after, funds)
    assert after.settled and not after.remaining and not after.mask.any()
    assert after.funding_log == {(u, 0): (1,) for u in buyers}
    assert all(after.debit[u] >= 1 for u in buyers)
    assert int(after.stock[mesh.sink]) == len(funds)
    assert np.array_equal(after.stock[:-1], rig.stock[:-1])
    # Each opposite local book is retained, so the final issue can be matched
    # even at peripheral doors outside the four surveyed bonds.
    words = [after.words(u).tobytes().hex() for u in observed]
    return pointer, words


def main(record):
    mesh, homes, doors, observed = setup()
    rng = Random(SEED)
    trace = sha256()
    trials = []
    for _ in range(TRIALS):
        pointer, books = sample(mesh, homes, doors, observed, rng)
        trace.update(pointer)
        trials.append(books)
    data = dict(
        seed=SEED,
        method="Wilson: ascending compact register, Random.randrange(3)",
        buyers=list(BUYERS),
        homes=observed,
        sink=mesh.sink,
        trees_sha256=trace.hexdigest(),
        roster={
            str(u): [
                doors[u],
                mesh.priority[u].tolist(),
                str(2 * mesh.names[u // 2] + u % 2),
            ]
            for u in observed
        },
        trials=trials,
    )
    raw = json.dumps(data, separators=(",", ":"), sort_keys=True).encode()
    path = HERE / "books.json.gz"
    if record:
        with path.open("xb") as output:
            output.write(gzip.compress(raw, mtime=0))
    assert raw == gzip.decompress(path.read_bytes())
    print(f"Verified {len(trials)} independently prepared native books.")


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions.")
    main(bool(sys.argv[1:]))
