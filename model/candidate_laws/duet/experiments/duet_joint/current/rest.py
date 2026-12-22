"""Separate full releases for the beat against a reference and the beat alone."""

from concurrent.futures import ProcessPoolExecutor
import gzip
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
import sys

import numpy as np

from . import run as current
from .. import run
from ..release import run as source
from ...duet_watch.ruler.run import STOPS, detector

ARCHIVE = Path(__file__).with_name("rest.gz")
SHOTS = 65536


def release(v, reference, rng):
    # Use the same tree for every payment. Only the exchange uses v.
    amp = current.launch(1)[:, 3:4].real * np.sqrt(2)
    odd = np.tile(np.eye(5)[4], (20, 1))
    ring = np.zeros_like(odd)
    ring[:, :3] = np.sign(run.twist(1).imag) / np.sqrt(2)
    x = (amp * ((odd + ring) / np.sqrt(2) if reference else odd)).astype(complex)
    phases = run.twist(0)
    assert np.max(abs(run.step(ring.astype(complex), v, phases) - ring)) < 1e-14
    books = [[] for _ in range(20)]
    for n in range(STOPS[-1] + 1):
        if n in STOPS:
            if reference:
                prob = detector(x, odd, ring)
            else:
                p = abs(x) ** 2
                prob = np.column_stack(
                    (p[:, 4], p[:, :4].sum(axis=1), np.zeros(20))
                ).ravel()
                assert abs(prob.sum() - 1) < 2e-11
                prob /= prob.sum()
            counts = rng.multinomial(SHOTS, prob).reshape(20, 3)
            for book, row in zip(books, counts.tolist(), strict=True):
                book.append(row)
        if n < STOPS[-1]:
            x = run.step(x, v, phases)
    delivered = run.publish(
        [json.dumps(b, separators=(",", ":")).encode() for b in books]
    )
    return [json.loads(delivered[h]) for h in range(20)]


def panel(setting):
    floor, w = setting
    rng = np.random.default_rng([20261222, 233, floor, w])
    pairs = list(source.matching(rng))
    if floor:
        sim, receipts = run.prepare(
            rng, [(a, b, 1) for a, b in pairs], np.full(20, floor), 5, w, law=run.Joint
        )
    else:
        sim, receipts = source.opening(pairs, rng)
    reports = [release(sim.directions(), ref, rng) for ref in (True, False)]
    return dict(setting=setting, receipts=receipts, reports=reports)


def save(workers, path=ARCHIVE):
    if not __debug__:
        raise RuntimeError("Enable accounting checks")
    settings = [(0, 20), *product((6, 20), (7, 20, 32))]
    with ProcessPoolExecutor(workers) as pool:
        out = json.dumps(
            list(pool.map(panel, settings)), separators=(",", ":")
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
