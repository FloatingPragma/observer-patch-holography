"""Launch a reference on the third contacts and read both output signs."""

import gzip
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
import sys

import numpy as np

from ...duet_cycle.memory import launch, step, twist
from ...duet_cycle.run import layout, publish
from ...duet_paid.meter import matching
from ..balance.run import prepare

SHOTS = 32768
STOPS = sorted({0, 1, 2} | {2**j - k for j in range(2, 13) for k in (0, 1)})
ANGLES = (2.007, 2.11032)
ARCHIVE = Path(__file__).with_name("beats.gz")


def reference(v):
    adj = layout()[0]
    third = twist(1) == 1
    assert (third.sum(axis=1) == 1).all()
    f = np.zeros_like(v)
    for i, slot in enumerate(third.argmax(axis=1)):
        f[i, slot] = v[i, 4]
        f[i, 4] = -v[i, slot]
        if adj[i][slot] < i:
            f[i] *= -1
    return f / np.linalg.norm(f, axis=1, keepdims=True)


def detector(x, v, f):
    plus = (v + f) / np.sqrt(2)
    minus = (v - f) / np.sqrt(2)
    a = (x * plus).sum(axis=1, keepdims=True)
    b = (x * minus).sum(axis=1, keepdims=True)
    c = (abs(x - a * plus - b * minus) ** 2).sum(axis=1, keepdims=True)
    prob = np.hstack((abs(a) ** 2, abs(b) ** 2, c)).ravel()
    assert abs(prob.sum() - 1) < 2e-11
    return prob / prob.sum()


def run(setting):
    background, mode, reverse = setting
    rng = np.random.default_rng([20261222, 228, *setting])
    edges = [(a, b, -1) for a, b in matching(layout()[0])]
    reserves = np.full(20, (6, 20)[background])
    sim, repairs = prepare(rng, edges, reserves, 5, 0 if mode == 1 else 32)
    angle = (0 if mode == 0 else ANGLES[background]) * (-1 if reverse else 1)
    phases = twist(angle)
    v = sim.directions()
    f = reference(v)
    assert np.max(abs(step(f.astype(complex), v, phases) - f)) < 1e-14
    x = launch(v)
    # Rotate the local direction towards the orthogonal reference.
    x = ((v + f) / np.sqrt(2)) * (v * x).sum(axis=1, keepdims=True)
    books = [[] for _ in range(20)]
    digests = []
    for n in range(STOPS[-1] + 1):
        if n in STOPS:
            prob = detector(x, v, f)
            draws = rng.choice(60, SHOTS, p=prob).astype(np.uint8)
            digests.append(sha256(draws.tobytes()).hexdigest())
            counts = np.bincount(draws, minlength=60).reshape(20, 3)
            for book, row in zip(books, counts, strict=True):
                book.append(row.tolist())
        if n < STOPS[-1]:
            x = step(x, v, phases)
    all_books = publish([json.dumps(b, separators=(",", ":")).encode() for b in books])
    return dict(
        setting=setting,
        repairs=repairs,
        digests=digests,
        reports=[json.loads(all_books[h]) for h in range(20)],
    )


def save(path=ARCHIVE):
    if not __debug__:
        raise RuntimeError("Enable accounting checks")
    out = json.dumps(
        [run(s) for s in product(range(2), range(3), range(2))], separators=(",", ":")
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
    save(*map(Path, sys.argv[1:]))
