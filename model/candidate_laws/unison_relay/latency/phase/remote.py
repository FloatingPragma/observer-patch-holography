"""Change one offer at 9 on the third write of fresh pair 11."""

import json
from pathlib import Path
import sys
import numpy as np
from ....unison_reply import packet
from ... import law
from ...watch import runs as archive
from . import fresh, runs

BOOK, DATA = runs.HERE / "remote_receipts.json", runs.HERE / "remote.npz"
SEED = fresh.SEED


def cases():
    for name, add in [("small", 0.1), ("large", 1.0)]:
        for j in (0, 2):
            yield f"{name}-{j}", add, j


class Offers(fresh.Offers):
    def __init__(self, add):
        super().__init__(11)
        self.add = add

    def normal(self, *, size):
        x = super().normal(size=size)
        if size == (2, 30) and self.count == 3:
            x[0, 7] += self.add
        return x


def pins():
    return dict(
        earlier=fresh.pins(),
        reference=packet.digest(fresh.BOOK),
        plan=packet.digest(runs.HERE / "REMOTE.md"),
        driver=packet.digest(Path(__file__)),
    )


def execute(job):
    folder, key, add, j = job

    def source(stream):
        if stream == SEED:
            return Offers(add)
        if stream == [SEED, 638]:
            return fresh.Detector(11)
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
    with packet.collider(repo) as folder:
        for case in cases():
            key, row, tape = execute((folder, *case))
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
