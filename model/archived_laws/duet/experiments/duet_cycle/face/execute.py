"""Observations at the first face and independent paid tests outside it."""

import gzip
from concurrent.futures import ProcessPoolExecutor
from copy import deepcopy
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
import sys

import numpy as np

from ...duet_paid.release import contact
from ..drain import aim, inward
from ..memory import Cycle, step, twist, detector
from ..run import duet, event, face, publish, seal, spend

SIZES = {1: 2**17, 2: 2**21, 4: 2**23, 6: 2**26}
STOPS = (17, 43, 123)
TRIALS = 512
ARCHIVE = Path(__file__).with_name("survey.gz")


def transfer(sim, h, root, rng):
    bills = bytearray()
    while h != root:
        j = inward(h, root)
        op = event(sim, tuple(sorted((h, j))), int(h > j), "reserve")
        row = spend(sim, op, rng)
        if row[-1] != 1:
            raise ValueError("Missing payment")
        bills.extend(row)
        h = j
    return bills


def prepare(rng):
    loads = np.ones(20, int)
    edges = []
    for a, b in rng.permutation(Cycle(loads).mesh.pair).tolist():
        if 5 not in (a, b) and loads[a] == loads[b] == 1:
            sign = int(rng.choice([-1, 1]))
            edges.append((a, b, sign))
            loads[a] += sign
            loads[b] -= sign
            if len(edges) == 4:
                break
    assert len(edges) == 4
    sim = Cycle(loads)
    sim.reserve2.fill(6)
    sim.reserve2[5] += 1
    sim.energy2 = sim.total()
    # Disjoint one-contact turns can all be prepared before the first question.
    initial = np.tile(np.eye(5, dtype=complex)[4], (20, 1))
    for a, b, s in edges:
        aim(sim, (a, b), s)
        initial[[a, b]] = sim.hands[[a, b]]
    sim.hands[:] = initial
    strict = [
        contact(sim, "strict", *((a, b) if s > 0 else (b, a)), rng) for a, b, s in edges
    ]
    assert all(row[4][-1][-2:] == [4, 4] for row in strict)
    recipients = rng.choice(
        [i for i in range(20) if loads[i] == 1 and i != 5], 4, replace=False
    )
    moves = [
        [a, j, transfer(sim, a, j, rng).hex()]
        for (a, _, _), j in zip(edges, recipients.tolist(), strict=True)
    ]
    assert np.max(abs(sim.hands[:, :4])) < 1e-12
    seal(sim)
    return sim, dict(edges=edges, contacts=strict, moves=moves)


def response(sim, home, stops):
    v = sim.directions()
    x = np.zeros((20, 5), complex)
    x[home] = v[home]
    phases = twist(0)
    out = {}
    for n in range(1, max(stops) + 1):
        x = step(x, v, phases)
        if n in stops:
            out[n] = detector(x, v)
    return out


def survey(sim, home, rng):
    results = []
    sim.debit(0, home)
    distributions = response(sim, home, SIZES)
    for n, trials in SIZES.items():
        total = np.zeros(40, dtype=np.int64)
        digest = sha256()
        for start in range(0, trials, 2**18):
            shots = min(2**18, trials - start)
            hit = rng.choice(40, shots, p=distributions[n]).astype(np.uint8)
            digest.update(hit.tobytes())
            total += np.bincount(hit, minlength=40)
        # Each possible zero payment leaves the same prepared registers.
        assert total.sum() == trials
        results.append([total.tolist(), digest.hexdigest()])
    sim.deposit(int(hit[-1]) % 20)
    seal(sim)
    return results


def opening(index):
    rng = np.random.default_rng([20261222, 224, index])
    sim, record = prepare(rng)
    record["survey"] = [survey(sim, h, rng) for h in range(5)]
    record["ready"] = [
        bytes(
            face(sim, duet.Opportunity("face", j, 0), rng) for _ in range(TRIALS)
        ).hex()
        for j in range(12)
    ]
    seal(sim)
    return sim, record


def paid(job):
    sim, index, h, n = job
    sim = deepcopy(sim)
    rng = np.random.default_rng([20261222, 225, index, h, n])
    delivery = transfer(sim, 5, h, rng)
    start = sim.reserve2.copy()
    outcomes = bytearray()
    bills = bytearray()
    for i in range(TRIALS):
        sim.debit(1, h)
        if i == 0:
            probability = response(sim, h, [n])[n]
        hit = int(rng.choice(40, p=probability))
        sim.deposit(hit % 20)
        outcomes.append(hit)
        bills.extend(transfer(sim, hit % 20, h, rng))
        seal(sim)
        assert np.array_equal(start, sim.reserve2)
    return [delivery.hex(), outcomes.hex(), bills.hex()]


def save(workers, path=ARCHIVE):
    if not __debug__:
        raise RuntimeError("Enable accounting checks")
    with ProcessPoolExecutor(workers) as pool:
        prepared = list(pool.map(opening, range(3)))
        jobs = [
            (prepared[i][0], i, h, n)
            for i, h, n in product(range(3), range(5, 20), STOPS)
        ]
        for (_, i, h, n), result in zip(jobs, pool.map(paid, jobs), strict=True):
            prepared[i][1].setdefault("paid", []).append(result)
    data = []
    for _, record in prepared:
        books = [{} for _ in range(20)]
        for h, row in enumerate(record["survey"]):
            books[h]["own"] = [a[h] for a, _ in row]
        received = publish([json.dumps(b).encode() for b in books])
        record["returns"] = [json.loads(received[h])["own"] for h in range(5)]
        data.append(record)
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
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
