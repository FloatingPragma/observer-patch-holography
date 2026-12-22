"""Complete Latch runs with a flat opening and matched loop noise."""

from itertools import product
import gzip
import json
from pathlib import Path
import sys
import numpy as np
from ..unison_clasp import setup
from ..unison_reply import packet
from ..unison_knot import runs
from . import law, acquire as A

ROUTES = ("idle", "short", "long")
N = 4
DATA = A.HERE / "loops.npz"
BOOK = A.HERE / "loops.json.gz"


class Opening(setup.Opening):
    def __init__(self, mode, polarity, k):
        super().__init__("long" if mode == "long" else "short", 1.1, 1, k, None)
        self.idle = mode == "idle"
        self.pol = polarity
        self.noise = np.random.default_rng([202612790, k])

    def normal(self, *, size):
        first = self.first
        raw = super().normal(size=size)
        if size == (12, 4):
            return self.noise.normal(size=size)
        if size != (2, 30):
            raise ValueError("unexpected stream")
        if first:
            if self.idle:
                raw[:, 1] = raw[::-1, 1]
            d = np.sign(raw[0] - raw[1]) * np.sqrt(3) * 2 * np.pi
            x = np.full(30, 0.25)
            x[[22, 15, 11]] = [3, -3, 1.5]
            return np.array([x + d, x - d]) * np.sqrt((1 - 1 / (x**2 + d**2)) / 6)
        return (raw - raw.mean(axis=0)) + self.pol / np.sqrt(6)


def arms():
    return product(range(N), ROUTES, (1, -1))


def pins():
    return dict(
        prior=A.pins("fit"),
        files={
            k: packet.digest(A.HERE / k)
            for k in ("LOOPS_PLAN.md", "loops.py", "../unison_clasp/setup.py")
        },
    )


def execute(folder, arm):
    k, route, pol = arm
    key = A.name(arm)

    def source():
        return Opening(route, pol, k + A.N).source

    actual = law.settle(0, setup.SEED, folder, source=source())
    replay = law.simulate(0, setup.SEED, source=source(), late=True)
    full = packet.full_digest(actual)
    if full != packet.full_digest(replay) or actual[0] != replay[0]:
        raise ValueError(("schedule", key))
    law.audit(*actual)
    info, tape, hand, seal = law.deliver(*actual, 0)
    if "seed" in info:
        raise ValueError("private data")
    seals = [seal]
    for site in range(1, 20):
        i, t, h, s = law.deliver(*actual, site)
        if (
            info != i
            or s["active_sha256"] != seal["active_sha256"]
            or not np.array_equal(h, hand)
            or set(t) != set(tape)
            or any(not np.array_equal(tape[c], t[c]) for c in t)
        ):
            raise ValueError(("agreement", key, site))
        seals.append(s)
    terminal = actual[2]["hand"][actual[2]["seal"] - 1, np.arange(20)]

    if info["passes"] != 2 or info["stop_flags"] != [3, 3, 1]:
        raise ValueError("unexpected route length")
    row = dict(
        full=full,
        law=actual[0]["law"],
        info=info,
        seals=seals,
        terminal=terminal.tolist(),
    )
    runs.verify(row, tape, hand)
    return key, row, dict(hand=hand, **tape)


def generate(repo):
    meta = pins()
    cases, arrays = {}, {}
    with packet.collider(repo) as folder:
        for arm in arms():
            key, row, t = execute(folder, arm)
            cases[key] = row
            for channel, v in t.items():
                arrays.setdefault(channel, []).append(v)
    data = {k: np.stack(v) for k, v in arrays.items()}
    if meta != pins():
        raise ValueError("changed preparation")
    if DATA.exists() or BOOK.exists():
        with np.load(DATA, allow_pickle=False) as d:
            for k, x in data.items():
                np.testing.assert_array_equal(d[k], x, strict=True)
        if json.loads(gzip.decompress(BOOK.read_bytes())) != dict(
            **meta, cases=cases, file=packet.digest(DATA)
        ):
            raise ValueError("changed receipt")
    else:
        np.savez_compressed(DATA, **data)
        payload = dict(**meta, cases=cases, file=packet.digest(DATA))
        BOOK.write_bytes(
            gzip.compress(json.dumps(payload, separators=(",", ":")).encode(), mtime=0)
        )
    print(len(cases), "settled")


def load():
    header = json.loads(gzip.decompress(BOOK.read_bytes()))
    rows = header.pop("cases")
    if header != dict(**pins(), file=packet.digest(DATA)) or list(rows) != list(
        map(A.name, arms())
    ):
        raise ValueError("protocol")
    with np.load(DATA, allow_pickle=False) as stored:
        data = dict(stored)
    if any(len(v) != len(rows) for v in data.values()):
        raise ValueError("trial count")
    for idx, arm in enumerate(arms()):
        row = rows[A.name(arm)]
        if row["law"] != law.LAW:
            raise ValueError("law")
        t = {k: v[idx] for k, v in data.items()}
        h = t.pop("hand")
        runs.verify(row, t, h)
        yield arm, (row["info"], t, h)


if __name__ == "__main__":
    generate(Path(sys.argv[1]))
