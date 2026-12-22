"""Independent L0 releases with the Duet and Counterturn instruments."""

import argparse
from functools import partial
from concurrent.futures import ProcessPoolExecutor
from hashlib import sha256
import gzip
from pathlib import Path
import numpy as np
from ... import candidate as duet
from ...openwave.calorimeter import flight
from .candidate import Counterturn

PANELS = ((0, 1, (0, 4, 6)), (1, 0, (0, 4, 6)), (1, 5, (0, 1, 2)), (0, 1, (1, 4, 6)))
COPIES = 1024
SEED = (20261222, 210)
HERE = Path(__file__).parent
FILES = (
    HERE.parents[1] / "openwave/remote_time/upper.bin.gz",
    HERE / "counterturn.bin.gz",
)
WAIT_PANELS = ((0, 1, (0, 0, 0)), (1, 0, (0, 0, 0)))
WAIT_COPIES = 2048
WAIT_FILES = (FILES[0].with_name("upper_waits.bin.gz"), HERE / "waits.bin.gz")


def opening(panel, modified, waits=False):
    graph, _, _ = flight.apparatus()
    a, b, extra = (WAIT_PANELS if waits else PANELS)[panel]
    loads = np.ones(20, int)
    loads[a] = 2
    loads[b] = 0
    sim = (Counterturn if modified else duet.ExponentialRepair)(loads, *graph)
    sim.reserve2.fill(6)
    np.add.at(sim.reserve2, list(extra), 1)
    sim.hands[:] = np.eye(5)[4]
    sim.energy2 = sim.total()
    sim.check()
    sim.budget_check()
    return sim


def one(index, modified, verify=None, waits=False, prepared=None):
    """The optional verifier sees a copy of the last conditional probabilities only."""
    panel, copy = divmod(index, WAIT_COPIES if waits else COPIES)
    rng = np.random.default_rng([SEED[0], SEED[1] + int(waits), panel, copy])
    sim = opening(panel, modified, waits) if prepared is None else prepared
    _, adj, bound = flight.apparatus()
    pages = [bytearray() for _ in range(20)]
    order = []
    while True:
        op = duet.proposal(rng, sim)
        homes = sim.actors(op)
        row, reply = sim.compare(op, rng)
        mask = sum(
            (r["answer"] == "ready") << k for k, r in enumerate(reply[: len(homes)])
        )
        code = flight.KINDS.index(op.kind)
        setting = code * 60 + len(homes) * op.index + op.choice
        # The participants all receive the proposal and reply bits.
        # Pack the reported prices relative to the floor (0..3).
        price = sum((v - 6) << (2 * i) for i, v in enumerate(row["before"]["reserve2"]))
        assert all(6 <= v <= 9 for v in row["before"]["reserve2"])
        status = flight.OUT.index(row["outcome"])
        labels = [r["answer"] for r in reply[len(homes) :]]
        flags = mask | (len(labels) // 2) << 5
        raw = bytes([setting, flags, status, price & 255, price >> 8, *labels])
        owner = homes[0]
        order.append((owner, len(pages[owner]), len(raw)))
        pages[owner].extend(raw)
        if row["outcome"] == "strict":
            assert (
                set(homes) == set((WAIT_PANELS if waits else PANELS)[panel][:2])
                and len(labels) == 4
            )
            if verify is not None:
                verify.extend(float(ans["probabilities"][4]) for ans in reply[-2:])
            break
    assert np.all(sim.load == 1) and np.max(abs(sim.cycles.T @ sim.electric)) <= 2
    sim.budget_check()
    assert duet.sphere._consent(sim.load, np.array(adj).T, bound) == 0
    sources = [1 << i for i in range(20)]
    for _ in range(bound):
        sources = [
            m | sources[a] | sources[b] | sources[c]
            for m, (a, b, c) in zip(sources, adj, strict=True)
        ]
    assert all(mask == (1 << 20) - 1 for mask in sources)
    # After delivery any home can fetch each packet by owner and offset.
    return b"".join(pages[i][k : k + n] for i, k, n in order)


def paired(index, waits=False):
    a = one(index, False, waits=waits)
    b = one(index, True, waits=waits)
    if a[:-2] != b[:-2]:
        raise AssertionError(f"Pre-tag reports differ at release {index}")
    return a, b


def generate(workers, directory=None, waits=False):
    if not __debug__:
        raise RuntimeError("Assertions required")
    with ProcessPoolExecutor(max_workers=workers) as pool:
        total = len(WAIT_PANELS) * WAIT_COPIES if waits else len(PANELS) * COPIES
        results = pool.map(partial(paired, waits=waits), range(total), chunksize=8)
        bundles = [bytearray(), bytearray()]
        for i, pair in enumerate(results, 1):
            for target, rows in zip(bundles, pair, strict=True):
                target.extend(rows)
            if i % 512 == 0:
                print(i, flush=True)
    for book, data in zip(WAIT_FILES if waits else FILES, bundles, strict=True):
        if directory is not None:
            directory.mkdir(parents=True, exist_ok=True)
            out = directory / book.name
            with out.open("xb") as f:
                f.write(gzip.compress(data, mtime=0))
        else:
            assert gzip.decompress(book.read_bytes()) == data
        print(book.name, len(data), sha256(data).hexdigest())


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--workers", type=int, default=2)
    parser.add_argument("--write", type=Path)
    parser.add_argument("--waits", action="store_true")
    args = parser.parse_args()
    generate(args.workers, args.write, args.waits)
