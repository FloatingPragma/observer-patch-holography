"""A fresh phase detector and independent continuations of the chosen encounter."""

from concurrent.futures import ProcessPoolExecutor
import json
from pathlib import Path
import sys
import numpy as np
from ....unison_reply import packet
from ... import law
from ...watch import runs as archive
from . import runs

BOOK, DATA = runs.HERE / "fresh_receipts.json", runs.HERE / "fresh.npz"
SEED = 202612337
N = 96


def cases():
    for k in range(N):
        for j in (0, 2):
            yield f"{k}-{j}", k, j


class Offers:
    def __init__(self, k):
        self.raw = np.random.default_rng(SEED)
        self.continue_with = np.random.default_rng([202612605, k, 2])
        self.count = 0

    def __getattr__(self, name):
        return getattr(self.raw, name)

    def normal(self, *, size):
        if size == (2, 30):
            self.count += 1
        return (self.raw if self.count <= 2 else self.continue_with).normal(size=size)


class Detector:
    def __init__(self, k):
        self.raw = np.random.default_rng([SEED, 638])
        self.probe = np.random.default_rng([202612605, k, 0])
        self.continue_with = np.random.default_rng([202612605, k, 1])
        self.count = 0

    def random(self, n):
        self.count += 1
        if self.count > 2:
            return self.continue_with.random(n)
        x = self.raw.random(n)
        if self.count == 2:
            # At this close only homes 1 and 2 precede 4 among the reads.
            x[2] = self.probe.random()
        return x


def pins():
    return dict(
        previous=runs.pins(),
        pairs=packet.digest(runs.BOOK),
        plan=packet.digest(runs.HERE / "FRESH.md"),
        driver=packet.digest(Path(__file__)),
    )


def execute(job):
    folder, key, k, j = job

    def source(stream):
        if stream == SEED:
            return Offers(k)
        if stream == [SEED, 638]:
            return Detector(k)
        raise ValueError("stream")

    opts = dict(phase=(2, j * np.pi / 2), source=source)
    raw = law.settle(0, SEED, folder, **opts)
    late = law.simulate(0, SEED, late=True, **opts)
    full = packet.full_digest(raw)
    if raw[0] != late[0] or full != packet.full_digest(late):
        raise ValueError("service")
    law.audit(*raw)
    i, t, h, seal = law.deliver(*raw, 0)
    if "seed" in i or list(np.flatnonzero(h[1])[:3]) != [1, 2, 4]:
        raise ValueError("wrong detector")
    seals = [seal]
    for who in range(1, 20):
        other, u, g, tag = law.deliver(*raw, who)
        if other != i or tag["active_sha256"] != seal["active_sha256"]:
            raise ValueError("disagreement")
        np.testing.assert_array_equal(g, h, strict=True)
        for label in t:
            np.testing.assert_array_equal(t[label], u[label], strict=True)
        seals.append(tag)
    return (
        key,
        dict(full=full, writes=len(h), seals=seals),
        dict(info=np.array(json.dumps(i, sort_keys=True)), hand=h, **t),
    )


def generate(repo):
    meta = pins()
    rows, arrays = {}, {}
    with packet.collider(repo) as folder, ProcessPoolExecutor(max_workers=6) as pool:
        for key, row, tape in pool.map(execute, [(folder, *case) for case in cases()]):
            rows[key] = row
            arrays.update({key + "_" + k: v for k, v in tape.items()})
    if meta != pins():
        raise ValueError("inputs changed")
    packet.save(BOOK, DATA, dict(**meta, cases=rows), arrays)
    print(len(rows), sum(r["writes"] for r in rows.values()), "writes")


def load():
    yield from archive.deliveries(BOOK, DATA, pins(), cases())


if __name__ == "__main__":
    generate(Path(sys.argv[1]))
