"""Inject a common shift into the first two offers on one seam."""

from itertools import product

from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import gzip
import json
import sys
import numpy as np

from ....unison_reply import packet
from ....chime import sphere, delivery
from ....unison import versions
from ....unison_thread.law import trigger
from ....unison_knot import records
from functools import lru_cache
from hashlib import sha256
from ... import law, acquire as A

SEEDS = (202612901, 202612902)
SOURCES = (61, 76, 80, 72, 66, 119, 74, 73, 62, 63, 2)

PANEL = (0, 1, 25, 27, 40, 43, 22, 23, 13, 20, 11, 10)
CAMPAIGNS = {
    "point": (1, SEEDS, SOURCES),
    "aperture": (1, range(202612903, 202612909), PANEL),
    "fine": (2, (202612909, 202612910), (179, 41)),
}

HERE = Path(__file__).parent
name = A.name
SHIFT = 1e-3


class Offers:
    def __init__(self, arm, level):
        self.factor = 4**level
        self.base = np.random.default_rng(arm[0])
        self.integers = self.base.integers
        self.permutation = self.base.permutation
        self.arm = arm
        self.writes = 0

    def normal(self, *, size):
        x = self.base.normal(size=size)
        if size == (2, 30 * self.factor):
            self.writes += 1
            if self.writes == 1:
                _, edge, sign = self.arm
                if sign:
                    x[:, edge] += sign * SHIFT / np.sqrt(6)
        elif size != (10 * self.factor + 2, 4):
            raise ValueError("unknown channel")
        return x


def execute(job):
    folder, arm, level = job
    n = 20 * 4**level
    key = name(arm)
    opening = arm[0]

    def source(seed):
        if seed == opening:
            return Offers(arm, level)
        if seed == [opening, 638]:
            return np.random.default_rng(seed)
        raise ValueError("stream")

    actual = law.settle(level, opening, folder, source=source)
    replay = law.simulate(level, opening, source=source, late=True)
    full = packet.full_digest(actual)
    if full != packet.full_digest(replay) or actual[0] != replay[0]:
        raise ValueError(("schedule", key))
    law.audit(*actual)
    info, tape, hand, seal = law.deliver(*actual, 0)
    if "seed" in info:
        raise ValueError("private data")
    seals = [seal]
    for site in range(1, n):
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
    terminal = actual[2]["hand"][actual[2]["seal"] - 1, np.arange(n)]

    meta = dict(
        probe=None,
        law=actual[0]["law"],
        info=info,
        full=full,
        seals=seals,
        terminal=terminal.tolist(),
    )
    return key, meta, dict(hand=hand, **tape)


def pins(phase):
    return dict(
        phase=phase,
        prior=A.pins("test"),
        files={
            k: packet.digest(HERE / k)
            for k in (
                "PLAN.md" if phase == "point" else "APERTURE_PLAN.md",
                "acquire.py",
                "../../fit.npz",
                "../../../unison_knot/memory.py",
                "../../../unison_knot/runs.py",
            )
        },
    )


def arms(phase):
    _, seeds, sources = CAMPAIGNS[phase]
    for seed in seeds:
        yield seed, -1, 0
        yield from product([seed], sources, (-1, 1))


def batch(folder, pool, phase):
    yield from pool.map(
        execute, [(folder, arm, CAMPAIGNS[phase][0]) for arm in arms(phase)]
    )


def paths(phase):
    return HERE / (phase + ".json.gz"), HERE / (phase + ".npz")


def generate(repo, phase="point"):
    book, path = paths(phase)
    meta = pins(phase)
    rows = {}
    parts = {}
    with packet.collider(repo) as folder, ProcessPoolExecutor(max_workers=4) as pool:
        for key, row, tape in batch(folder, pool, phase):
            rows[key] = row
            for label, array in tape.items():
                parts.setdefault(label, []).append(array)
            if len(rows) % 4 == 0:
                print(len(rows), "settled", flush=True)
    if meta != pins(phase):
        raise ValueError("changed inputs")
    arrays = {k: np.concatenate(v, axis=0) for k, v in parts.items()}
    if path.exists() or book.exists():
        with np.load(path, allow_pickle=False) as ref:
            if set(ref.files) != set(arrays):
                raise ValueError("channels")
            for k, v in arrays.items():
                np.testing.assert_array_equal(ref[k], v, strict=True)
        if json.loads(gzip.decompress(book.read_bytes())) != dict(
            **meta, file=packet.digest(path), cases=rows
        ):
            raise ValueError("receipt")
    else:
        np.savez_compressed(path, **arrays)
        data = dict(**meta, file=packet.digest(path), cases=rows)
        book.write_bytes(
            gzip.compress(json.dumps(data, separators=(",", ":")).encode(), mtime=0)
        )
    print(len(rows), "settled", len(arrays["hand"]), "writes")


@lru_cache(maxsize=None)
def routes(level, site):
    info = dict(neighbors=sphere.adjacency(sphere.sphere(level).tolist()))
    info["flood"] = sphere._flood(info["neighbors"])
    local = [dict(home=a, neighbors=r) for a, r in enumerate(info["neighbors"])]
    return delivery.receive(info, local, site)[1]


def verify(row, tape, h):
    info = row["info"]
    n = 20 * 4 ** info["level"]
    T = info["passes"]
    if "seed" in info or len(row["seals"]) != n or len(row["terminal"]) != n:
        raise ValueError("receipt shape")
    with versions.active_reads(trigger):
        records.verify(info, tape, h)
        root = records.replay(info, tape, h, sphere._codes(info).reshape(n, T, 3)).root
    digest = sha256(root.tobytes()).hexdigest()
    for a, s in enumerate(row["seals"]):
        paths = routes(info["level"], a)
        if (
            s["receiver"] != a
            or s["active_sha256"] != digest
            or s["last_repair"] != T
            or s["last_receipt"] != T + paths[-1][1]
            or s["seal"] != s["last_receipt"] + 1
        ):
            raise ValueError("invalid receipt")
        versions.check_seal(
            paths,
            T,
            a,
            root[a],
            digest,
            row["terminal"][a],
            np.frombuffer(bytes.fromhex(s["local_sha256"]), dtype="u1"),
        )


def load(phase="point"):
    book, path = paths(phase)
    header = json.loads(gzip.decompress(book.read_bytes()))
    rows = header.pop("cases")
    specs = list(arms(phase))
    if header != dict(**pins(phase), file=packet.digest(path)) or list(rows) != list(
        map(name, specs)
    ):
        raise ValueError("protocol")
    with np.load(path, allow_pickle=False) as stored:
        data = dict(stored)
    start = 0
    for arm in specs:
        row = rows[name(arm)]
        info = row["info"]
        if row["law"] != law.LAW or info["level"] != CAMPAIGNS[phase][0]:
            raise ValueError("wrong law or level")
        stop = start + info["passes"]
        tape = {k: v[start:stop] for k, v in data.items()}
        h = tape.pop("hand")
        verify(row, tape, h)
        yield arm, row["probe"], (info, tape, h)
        start = stop
    if any(len(v) != start for v in data.values()):
        raise ValueError("surplus rows")


if __name__ == "__main__":
    for phase in sys.argv[2:] or CAMPAIGNS:
        generate(Path(sys.argv[1]), phase)
