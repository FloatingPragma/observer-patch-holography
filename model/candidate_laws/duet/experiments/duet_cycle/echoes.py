"""A deposit by 5, a survey by 0, and a prediction experiment at 13."""

import gzip
from concurrent.futures import ProcessPoolExecutor
from hashlib import sha256
import json
from pathlib import Path
import sys

import numpy as np

from ..duet_paid.meter import distances
from .memory import Cycle, detector, flight, layout, step, twist
from .run import event, publish, seal, spend

SURVEY = (
    480,
    1160,
    1496,
    1680,
    1000,
    2040,
    1660,
    964,
    756,
    1232,
    1312,
    1364,
    1876,
    208,
    1756,
    556,
    1896,
    1156,
    340,
    1920,
    236,
    248,
    1944,
    1632,
)
CHECK = (464, 128, 1616, 852, 1692, 944)
FIRST, SECOND = 384, 512
ARCHIVE = Path(__file__).with_name("echoes.gz")


def transfer(sim, h, rng):
    d = distances(13)
    replies = bytearray()
    while h != 13:
        j = min(i for i in layout()[0][h] if d[i] < d[h])
        op = event(sim, tuple(sorted((h, j))), int(h > j), "reserve")
        row = spend(sim, op, rng)
        assert row[-1] == 1
        replies.extend(row)
        h = j
    return replies


def experiment(sim, home, price, stops, trials, books, rng):
    start = sim.reserve2.copy()
    outcomes = bytearray()
    bills = bytearray()
    replies = bytearray()
    sim.debit(price, home)
    # Only the deterministic prefix through each chosen stop is shared.
    v = sim.directions()
    x = np.zeros((20, 5), complex)
    x[home] = v[home]
    phases = twist(0)
    predictions = {}
    for n in range(1, max(stops) + 1):
        x = step(x, v, phases)
        if n in stops:
            predictions[n] = detector(x, v)
    for n in stops:
        for _ in range(trials):
            if outcomes:
                sim.debit(price, home)
            hit = int(rng.choice(40, p=predictions[n]))
            target = hit % 20
            sim.deposit(target)
            replies.append(int(hit == home))
            outcomes.append(hit)
            if price:
                bills.extend(transfer(sim, target, rng))
            seal(sim)
            assert np.array_equal(start, sim.reserve2)
    books[home]["local"] = replies.hex()
    # Joint stop reports are opened only to check the local returns and bills.
    books[home]["detectors"] = outcomes.hex()
    books[home]["bills"] = bills.hex()


def series(pair):
    index, w = pair
    rng = np.random.default_rng([20261222, 222, index])
    sim = Cycle(np.ones(20, int))
    sim.hands[:] = np.eye(5)[4]
    sim.reserve2.fill(6)
    sim.reserve2[0] += 1
    sim.reserve2[5] += w
    sim.energy2 = sim.total()
    seal(sim)
    sim.debit(w)
    detected = int(rng.choice(40, p=flight(sim.directions(), 0, 37)))
    sim.deposit(detected % 20)
    seal(sim)
    books = [{} for _ in range(20)]
    books[5]["debit"] = int(w)
    books[detected % 20]["deposit"] = detected
    experiment(sim, 0, 0, SURVEY, FIRST, books, rng)
    books[0]["delivery"] = transfer(sim, 0, rng).hex()
    seal(sim)
    experiment(sim, 13, 1, CHECK, SECOND, books, rng)
    received = publish([json.dumps(b, sort_keys=True).encode() for b in books])
    return [json.loads(received[h]) for h in range(20)]


def save(workers, path=ARCHIVE):
    if not __debug__:
        raise RuntimeError("Enable accounting checks")
    with ProcessPoolExecutor(workers) as pool:
        data = list(
            pool.map(
                series,
                enumerate(np.random.default_rng([20261222, 221]).permutation(33)),
            )
        )
    raw = json.dumps(data, separators=(",", ":"), sort_keys=True).encode()
    if path.exists():
        if gzip.decompress(path.read_bytes()) != raw:
            raise ValueError("Different survey")
    else:
        path.parent.mkdir(parents=True, exist_ok=True)
        with path.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    print(len(raw), sha256(raw).hexdigest())


if __name__ == "__main__":
    save(int(sys.argv[1]), *map(Path, sys.argv[2:]))
