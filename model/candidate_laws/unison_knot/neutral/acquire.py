"""Opposed drives. Run each detector pair through consent and delivery."""

from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import gzip
import json
import sys
import numpy as np

from ...unison_reply import packet
from ..recoil import acquire as run
from ...chime import ports
from .. import law, runs

HERE = Path(__file__).parent
BOOK = HERE / "receipts.json.gz"
DATA = HERE / "deliveries.npz"
SEED = run.SEED
N = 320
STEPS = 18
SERIES = [(p, q, j) for q in (1, 5) for j in (-3, 3) for p in (1, 5)]
SCANS = SERIES + [(p, q, j) for q in (1, 5) for j in (-1, 1) for p in (1, 5)]


def ray(x, m):
    y = m @ x
    v = y - np.vdot(x, y) * x
    return (x + 1j * v / np.linalg.norm(v)) / np.sqrt(2)


AT3 = ray(run.D, ports.Q[5] - ports.Q[1])
AT9 = ray(run.T, ports.P[1] - ports.P[5])


class Meter(run.Drive):
    def __init__(self, p, q, j, k):
        super().__init__(1, 0, k)
        self.new = run.stream(q, j, 4000 + k, 0)
        self.left = p
        self.right = q
        self.angle = np.pi * j / 6

    def normal(self, *, size):
        x = super().normal(size=size)
        if self.count == 1:
            if size == 30:
                x[[14, 24, 23, 26]] += np.array([-1.0, -1.0, 0.55, 0.65]) / np.sqrt(3)
            if size == (2, 30):
                z = self.angle * np.array([1, -1]) / np.sqrt(2)
                x[:, 1 if self.left == 1 else 4] += -z if self.left == 1 else z
                x[:, 23 if self.right == 1 else 26] += z if self.right == 1 else -z
        return x


def settings(p, q, j, k, probes=None):
    def source(seed):
        if seed == run.SEED:
            return Meter(p, q, j, k)
        if seed == [run.SEED, 638]:
            return run.Detector(q, j, 4000 + k, probes)
        raise ValueError("draw stream")

    def instrument(write, site):
        if write == 2 and site in (3, 9):
            return AT3 if site == 3 else AT9
        return run.AXIS

    return dict(source=source, instrument=instrument)


def execute(job):
    folder, key, p, q, j, k, probes = job
    seed = SEED
    actual = law.settle(0, seed, folder, **settings(p, q, j, k, probes))
    replay = law.simulate(0, seed, late=True, **settings(p, q, j, k, probes))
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
        prior=run.pins(),
        files={name: packet.digest(HERE / name) for name in ("PLAN.md", "acquire.py")},
    )


def cases():
    for p, q, j in SERIES:
        for k in range(N):
            yield f"{p}/{q}/{j}/{k}", p, q, j, k


def scan(job):
    folder, p, q, j = job
    bounds = np.array([[0.0, 1.0], [0.0, 1.0]])
    rows = []
    for step in range(STEPS):
        mid = bounds.mean(axis=1)
        row = execute((folder, f"{p}/{q}/{j}/probe{step}", p, q, j, N, mid.tolist()))
        rows.append(row)
        signs = row[2]["hand"][1, [3, 9]]
        bounds[[0, 1], (signs < 0).astype(int)] = mid
    return rows


def batch(folder, pool):
    jobs = [(folder, *case, None) for case in cases()]
    yield from pool.map(execute, jobs, chunksize=4)
    for scanrows in pool.map(scan, [(folder, p, q, j) for p, q, j in SCANS]):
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
        (f"{p}/{q}/{j}/probe{step}", p, q, j, N + step)
        for p, q, j in SCANS
        for step in range(STEPS)
    ]
    if header != dict(**pins(), file=packet.digest(path)) or list(rows) != [
        key for key, *_ in names
    ]:
        raise ValueError("protocol")
    with np.load(path, allow_pickle=False) as stored:
        data = dict(stored)
    if any(len(v) != 2 * len(rows) for v in data.values()):
        raise ValueError("extra or missing record")
    for idx, (key, p, q, j, k) in enumerate(names):
        row = rows[key]
        if row["law"] != law.LAW or row["info"]["passes"] != 2:
            raise ValueError("law or duration")
        tape = {label: v[2 * idx : 2 * idx + 2] for label, v in data.items()}
        h = tape.pop("hand")
        runs.verify(row, tape, h)
        yield p, q, j, k, row["probe"], (row["info"], tape, h)


if __name__ == "__main__":
    generate(Path(sys.argv[1]))
