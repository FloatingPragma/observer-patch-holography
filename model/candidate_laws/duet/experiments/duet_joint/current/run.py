"""Accumulate full detector distributions for independent random stopping."""

from concurrent.futures import ProcessPoolExecutor
from copy import deepcopy
import gzip
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
import sys

import numpy as np

from .. import run
from ..release import run as source
from ...duet_cycle.run import duet, face

SEED = [20261222, 232]
TURNS = (0.15, 0.88, 2.10, 1.40)
SHOTS = 2**27
REPEATS = 4096
ARCHIVE = Path(__file__).with_name("currents.gz")


def delays():
    prob = np.ones(1)
    for _ in range(16):
        prob = np.convolve(prob, np.full(96, 1 / 96))
    return prob


def launch(sign):
    x = np.zeros((20, 5), complex)
    x[5, 3] = 1
    for i, j, c, s in source.GATES:
        x[i, 3], x[j, 3] = c * x[i, 3], s * x[i, 3]
    x[:, 3] /= np.sqrt(2)
    x[:, 4] = sign * 1j * x[:, 3]
    return x


def law(v, angle, sign):
    x = launch(sign)
    phases = run.twist(angle)
    prob = np.zeros_like(v)
    for stop, weight in enumerate(delays()):
        if stop:
            x = run.step(x, v, phases)
        prob += weight * abs(x) ** 2
    assert abs(prob.sum() - 1) < 2e-11
    return prob.ravel() / prob.sum()


def ready(sim, rng):
    i = next(i for i, homes in enumerate(sim.face_homes) if 5 in homes)
    j = sim.face_homes[i].index(5)
    op = duet.Opportunity("face", i, 0)
    masks = bytes(face(sim, op, rng) for _ in range(REPEATS))
    run.seal(sim)
    assert np.max(abs(sim.hands[:, :4])) < 1e-12
    return [i, masks.hex(), sum((m >> j) & 1 for m in masks)]


def panel(job):
    index, setting = job
    rng = np.random.default_rng([*SEED, index])
    pairs = list(source.matching(rng))
    if setting is None:
        sim, receipts = source.opening(pairs, rng)
    else:
        floor, payment = setting
        edges = [(a, b, 1) for a, b in pairs]
        sim, bills = run.prepare(
            rng, edges, np.full(20, floor), 5, payment, law=run.Joint
        )
        receipts = dict(strict=bills)
    books = [dict(slots=[]) for _ in range(20)]
    v = sim.directions()
    for turn, sign in product(TURNS, (1, -1)):
        prob = law(v, turn, sign)
        counts = rng.multinomial(SHOTS, prob).reshape(20, 5)
        for book, row in zip(books, counts.tolist(), strict=True):
            book["slots"].append(row)
    books[5]["ready"] = ready(sim, rng)
    hit = int(rng.choice(100, p=prob))
    h = hit // 5
    before = run.empty(deepcopy(sim), h, rng)
    sim.deposit(h)
    run.seal(sim)
    books[h]["offers"] = [hit, before, run.empty(sim, h, rng)]
    copies = run.publish([json.dumps(b, separators=(",", ":")).encode() for b in books])
    return dict(
        books=[json.loads(copies[h]) for h in range(20)],
        receipts=receipts,
    )


def save(workers, path=ARCHIVE):
    if not __debug__:
        raise RuntimeError("Enable accounting checks")
    settings = [None, *product((6, 20), (7, 20, 32))]
    np.random.default_rng(SEED).shuffle(settings)
    with ProcessPoolExecutor(workers) as pool:
        out = json.dumps(
            list(pool.map(panel, enumerate(settings))), separators=(",", ":")
        ).encode()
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
