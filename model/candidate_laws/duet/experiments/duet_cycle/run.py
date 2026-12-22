"""Run independent complete spheres. Publish the opening and collection reports."""

import gzip
from concurrent.futures import ProcessPoolExecutor
from hashlib import sha256
from itertools import product
from pathlib import Path
import sys

import numpy as np

from ... import candidate as duet
from ...quantum.instrument import event
from ..duet_paid.release import layout, seal
from .memory import Cycle, flight

SHOTS = 2048
STOPS = tuple(1 << j for j in range(9))
ANGLES = (0, 1 / 64, np.pi / 3)
PANELS = tuple(product((0, 16), (0, 1, 16, 32)))
ARCHIVE = Path(__file__).with_name("packets.gz")


def publish(reports):
    """Pass immutable prefixes to neighbours. Each origin keeps its own copy."""
    adj, _, depth = layout()
    books = [{i: bytes(row)} for i, row in enumerate(reports)]
    for _ in range(depth):
        books = [
            books[i] | books[a] | books[b] | books[c] for i, (a, b, c) in enumerate(adj)
        ]
    assert len(books[0]) == 20 and all(b == books[0] for b in books)
    return books[0]


def face(sim, op, rng):
    record, answers = sim.compare(op, rng)
    assert (
        record["outcome"] in ("stable", "waiting")
        and record["before"] == record["after"]
    )
    assert tuple(a["home"] for a in answers) == sim.face_homes[op.index]
    return sum((a["answer"] == "ready") << j for j, a in enumerate(answers))


def spend(sim, op, rng):
    messages = bytearray()
    while True:
        record, answers = sim.compare(op, rng)
        mask = sum((a["answer"] == "ready") << j for j, a in enumerate(answers))
        messages.append(mask)
        if record["outcome"] != "waiting":
            assert mask == 3 and record["outcome"] in ("transferred", "empty_reserve")
            messages.append(int(record["outcome"] == "transferred"))
            return messages
        assert mask < 3 and record["before"] == record["after"]


def run(setting, shots=SHOTS):
    d, w, k, n = setting
    rng = np.random.default_rng([20261222, 220, d, w, k, n])
    sim = Cycle(np.ones(20, int))
    faces = [
        duet.Opportunity(
            "face", next(i for i, f in enumerate(sim.face_homes) if h in f), 0
        )
        for h in range(20)
    ]
    offers = [
        event(sim, tuple(sorted((h, a))), int(h > a), "reserve")
        for h, (a, _, _) in enumerate(layout()[0])
    ]
    reports = [bytearray() for _ in range(20)]
    for j in range(shots):
        # Blank singles never write. Reset every mutable preparation between shots.
        assert not sim.occupied and not sim.electric.any() and np.all(sim.load == 1)
        sim.hands[:] = np.eye(5)[4]
        sim.reserve2.fill(6 + d)
        sim.reserve2[5] += w
        sim.energy2 = sim.total()
        sim.debit(w)
        seal(sim)
        before = face(sim, faces[0], rng)
        if j == 0:
            # The ready question leaves each axial hand on its original ray.
            v = sim.directions()
            probs = [flight(v, sign * ANGLES[k], n) for sign in (1, -1)]
        detected = int(rng.choice(40, p=probs[j % 2]))
        h = detected % 20
        sim.deposit(h)
        after = face(sim, faces[h], rng)
        payments = spend(sim, offers[h], rng)
        seal(sim)
        # A local receipt for each completed exchange, run-length encoded.
        for owner, book in enumerate(reports):
            book.extend((2 * n + (owner == h)).to_bytes(2, "little"))
        reports[0].append(before)
        reports[h].extend([detected, after])
        reports[h].extend(payments)
    # The low bit marks a detection. A silent run still has a receipt.
    return publish(reports)


def save(workers, path=ARCHIVE):
    if not __debug__:
        raise RuntimeError("Enable accounting checks")
    settings = list(product((0, 16), (0, 1, 16, 32), range(3), STOPS))
    with ProcessPoolExecutor(workers) as pool:
        out = bytearray()
        for i, book in enumerate(pool.map(run, settings)):
            for h in range(20):
                out.extend(len(book[h]).to_bytes(4, "little"))
                out.extend(book[h])
            if (i + 1) % 27 == 0:
                print(i + 1, flush=True)
    if path.exists():
        if gzip.decompress(path.read_bytes()) != out:
            raise ValueError("Different records")
    else:
        path.parent.mkdir(parents=True, exist_ok=True)
        with path.open("xb") as f:
            f.write(gzip.compress(out, mtime=0))
    print(len(out), sha256(out).hexdigest())


if __name__ == "__main__":
    save(int(sys.argv[1]), *map(Path, sys.argv[2:]))
