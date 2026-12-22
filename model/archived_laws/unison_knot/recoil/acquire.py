"""Acquire complete Knot settlements under two independently oriented drives."""

from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import gzip
import json
import sys
import numpy as np

from ...unison_reply import packet
from ...unison_spindle import law as spindle
from ...chime import ports
from .. import law, runs

HERE = Path(__file__).parent
BOOK = HERE / "receipts.json.gz"
DATA = HERE / "deliveries.npz"
SEED = runs.SEED
N = 320
STEPS = 17
SERIES = ((1, 0), (1, -3), (1, 3), (5, -3), (5, 3))
SCANS = SERIES + ((1, -1), (1, 1), (5, -1), (5, 1))
T, D = (spindle.STEP @ spindle.STEP)[:, [0, 3]].T
AXIS = np.r_[ports.N[1], 0j, 0j]


def stream(p, j, k, c):
    return np.random.default_rng([202612620, p, j + 3, k, c])


class Drive:
    def __init__(self, p, j, k):
        self.p = p
        self.z = np.pi * j / 6
        self.base = np.random.default_rng(SEED)
        self.new = stream(p, j, k, 0)
        self.count = 0

    def integers(self, top, *, size):
        return self.base.integers(top, size=size)

    def permutation(self, n):
        return self.base.permutation(n)

    def normal(self, *, size):
        x = self.base.normal(size=size)
        if size == (2, 30):
            self.count += 1
            amp = 2 * np.pi * np.sign(x[0] - x[1])
            common = x.mean(axis=0)
            if self.count == 1:
                if self.p == 1:
                    amp[3] -= self.z
                elif self.p == 5:
                    amp[4] += self.z
                else:
                    raise ValueError("port")
            if self.count == 2:
                common[2] = self.new.normal() / np.sqrt(2)
            x = common + np.array([1.0, -1.0])[:, None] * amp / np.sqrt(2)
        elif size == 30:
            if self.count == 1:
                x[[2, 9, 14, 18, 19]] += [-1, 0.4, 1, 0.3, 1]
            elif self.count == 2:
                x = self.new.normal(size=30)
        return x


class Detector:
    def __init__(self, p, j, k, probes):
        self.first = np.random.default_rng([SEED, 638])
        self.later = stream(p, j, k, 1)
        self.probes = probes

    def random(self, n):
        if self.first is not None:
            x = self.first.random(n)
            self.first = None
            return x
        x = self.later.random(n)
        if self.probes is not None:
            # Verify both slots from the signed reads at delivery.
            x[[2, 4]] = self.probes
            self.probes = None
        return x


def settings(p, j, k, probes):
    def source(seed):
        if seed == SEED:
            return Drive(p, j, k)
        if seed == [SEED, 638]:
            return Detector(p, j, k, probes)
        raise ValueError("unexpected stream")

    def instrument(write, site):
        if write == 2:
            if site == 12:
                return T
            if probes is not None:
                if site in (3, 9):
                    return AXIS
            elif site == 3:
                return (T + 1j * D) / np.sqrt(2)

    return dict(source=source, instrument=instrument)


def execute(job):
    folder, key, p, j, k, probes = job
    seed = SEED
    actual = law.settle(0, seed, folder, **settings(p, j, k, probes))
    replay = law.simulate(0, seed, late=True, **settings(p, j, k, probes))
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
    if (
        len(hand) != 2
        or list(np.flatnonzero(hand[1])[[2, 4]]) != [3, 9]
        or not hand[1, 12]
    ):
        raise ValueError("read location")
    meta = dict(
        probe=probes,
        law=actual[0]["law"],
        info=info,
        full=full,
        seals=seals,
        terminal=terminal.tolist(),
    )
    return key, meta, dict(hand=hand, **tape)


def pins():
    return dict(
        prior=runs.pins(),
        files={name: packet.digest(HERE / name) for name in ("PLAN.md", "acquire.py")},
    )


def cases():
    for p, j in SERIES:
        for k in range(N):
            yield f"{p}/{j}/{k}", p, j, k


def scan(job):
    folder, p, j = job
    bounds = np.array([[0.0, 1.0], [0.0, 1.0]])
    rows = []
    for step in range(STEPS):
        mid = bounds.mean(axis=1)
        row = execute((folder, f"{p}/{j}/probe{step}", p, j, N, mid.tolist()))
        rows.append(row)
        signs = row[2]["hand"][1, [3, 9]]
        bounds[[0, 1], (signs < 0).astype(int)] = mid
    return rows


def batch(folder, pool):
    jobs = [(folder, *case, None) for case in cases()]
    yield from pool.map(execute, jobs, chunksize=4)
    for scanrows in pool.map(scan, [(folder, p, j) for p, j in SCANS]):
        yield from scanrows


def generate(repo):
    book, path = BOOK, DATA
    meta = pins()
    rows = {}
    parts = {}
    with packet.collider(repo) as folder, ProcessPoolExecutor(max_workers=6) as pool:
        for key, row, tape in batch(folder, pool):
            rows[key] = row
            for label, array in tape.items():
                parts.setdefault(label, []).append(array)
            if len(rows) % 256 == 0:
                print(len(rows), "settled", flush=True)
    if meta != pins():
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


def load():
    book, path = BOOK, DATA
    header = json.loads(gzip.decompress(book.read_bytes()))
    rows = header.pop("cases")
    names = list(cases()) + [
        (f"{p}/{j}/probe{step}", p, j, N + step)
        for p, j in SCANS
        for step in range(STEPS)
    ]
    if header != dict(**pins(), file=packet.digest(path)) or list(rows) != [
        key for key, _, _, _ in names
    ]:
        raise ValueError("protocol")
    with np.load(path, allow_pickle=False) as stored:
        data = dict(stored)
    if any(len(v) != 2 * len(rows) for v in data.values()):
        raise ValueError("extra or missing record")
    for idx, (key, p, j, k) in enumerate(names):
        row = rows[key]
        if row["law"] != law.LAW or row["info"]["passes"] != 2:
            raise ValueError("law or duration")
        tape = {label: v[2 * idx : 2 * idx + 2] for label, v in data.items()}
        h = tape.pop("hand")
        runs.verify(row, tape, h)
        yield p, j, k, row["probe"], (row["info"], tape, h)


if __name__ == "__main__":
    generate(Path(sys.argv[1]))
