"""Knot on three matched L0 preparations. See CROSS_PLAN.md before use."""

from concurrent.futures import ProcessPoolExecutor
from functools import lru_cache
from pathlib import Path
import gzip
import json
import sys

import numpy as np
from ..unison_reply import packet
from . import law, runs, read

HERE, SEED = runs.HERE, runs.SEED
BOOK, DATA = HERE / "cross_receipts.json.gz", HERE / "cross.npz"
PAIR_BOOK, PAIR_DATA = HERE / "payment_receipts.json.gz", HERE / "payment.npz"
N, STEPS = 384, 16
POLARITIES = (-1, 0, 1)


@lru_cache(maxsize=1)
def calibration():
    arm = next(a for key, a in runs.circle_runs.load() if key == str(SEED))
    ref = read.paths(arm)
    T, D = ref[3].T
    # Undo just the second turn on the 15 -> 3 route to separate the
    # two triplet contributions. The subtracted column has no doublet.
    skip = read.paths(arm, 15)[3][:, 0]
    rotating = (skip - T) / (np.exp(1j * np.pi / 6) - 1)
    w = np.vdot(rotating, rotating).real
    u = (T - rotating) / np.sqrt(1 - w)
    v = rotating / np.sqrt(w)
    rot = np.column_stack((u, v, D))
    np.testing.assert_allclose(rot.conj().T @ rot, np.eye(3), rtol=0, atol=1e-12)
    h = (u + 1j * v) / np.sqrt(2)
    z = np.vdot(h, T)
    h *= z / abs(z)
    np.testing.assert_allclose(np.vdot(h, T), 1 / np.sqrt(2), atol=1e-12)
    return {12: ref[12][:, 0], 3: (h + 1j * D) / np.sqrt(2)}, float(w), arm


def instrument(write, site):
    if write == 2:
        return calibration()[0].get(site)


class Loading:
    """External adjustments to draws at initialization and meters only."""

    def __init__(self, q, k):
        self.base = np.random.default_rng(SEED)
        self.new = np.random.default_rng([202612612, q + 1, k, 0])
        self.q = q
        self.count = 0

    def integers(self, top, *, size):
        raw = self.base.integers(top, size=size)
        raw[2] = (6, 1, 0)[1 + self.q]
        raw[3] = (0, 1, 6)[1 + self.q]
        return raw

    def permutation(self, n):
        return self.base.permutation(n)

    def normal(self, *, size):
        x = self.base.normal(size=size)
        if size == (2, 30):
            self.count += 1
            if self.count == 1 and self.q == 1:
                x[0, 3] += 2 * np.pi * np.sqrt(2)
            if self.count == 2:
                x[:, 2] += self.new.normal() / np.sqrt(2) - x[:, 2].mean()
        elif size == 30:
            if self.count == 1:
                x[2] -= 1
            elif self.count == 2:
                x = self.new.normal(size=30)
        return x


class Draws:
    def __init__(self, q, k, u):
        self.opening = np.random.default_rng([SEED, 638])
        self.new = np.random.default_rng([202612612, q + 1, k, 1])
        self.u = u

    def random(self, n):
        if self.opening is not None:
            x = self.opening.random(n)
            self.opening = None
            return x
        x = self.new.random(n)
        if self.u is not None:
            # Site 3 is the third active read on write two. Check in execute.
            x[2] = self.u
            self.u = None
        return x


def settings(q, k, u):
    def source(seed):
        if seed == SEED:
            return Loading(q, k)
        if seed == [SEED, 638]:
            return Draws(q, k, u)
        raise ValueError("draw stream")

    return dict(source=source, instrument=instrument)


def execute(job):
    folder, key, q, k, u, reverse = job
    phase = (8, np.pi) if reverse else None
    seed = SEED
    actual = law.settle(0, seed, folder, phase=phase, **settings(q, k, u))
    replay = law.simulate(0, seed, late=True, phase=phase, **settings(q, k, u))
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
    if len(hand) != 2 or np.flatnonzero(hand[1])[2] != 3 or not hand[1, 12]:
        raise ValueError("read location")
    meta = dict(
        probe=u,
        law=actual[0]["law"],
        info=info,
        full=full,
        seals=seals,
        terminal=terminal.tolist(),
    )
    return key, meta, dict(hand=hand, **tape)


def pins(reverse):
    return dict(
        prior=runs.pins(),
        phase_at_8="pi" if reverse else "zero",
        pairing=packet.digest(HERE / "PAYMENT_PLAN.md") if reverse else None,
        files={
            name: packet.digest(HERE / name)
            for name in ("cross.py", "CROSS_PLAN.md", "read.py")
        },
    )


def cases(reverse):
    for q in POLARITIES:
        if reverse and q == 0:
            continue
        for k in range(N):
            yield f"{q}/{k}", q, k


def batch(folder, pool, reverse):
    jobs = [(folder, name, q, k, None, reverse) for name, q, k in cases(reverse)]
    yield from pool.map(execute, jobs, chunksize=4)
    if reverse:
        return
    for q in POLARITIES:
        lo, hi = 0.0, 1.0
        for j in range(STEPS):
            mid = (lo + hi) / 2
            row = execute((folder, f"{q}/probe{j}", q, N, mid, False))
            yield row
            if row[2]["hand"][1, 3] > 0:
                lo = mid
            else:
                hi = mid


def files(reverse):
    return (PAIR_BOOK, PAIR_DATA) if reverse else (BOOK, DATA)


def generate(repo, reverse=False):
    book, path = files(reverse)
    meta = pins(reverse)
    rows = {}
    parts = {}
    calibration()
    with packet.collider(repo) as folder, ProcessPoolExecutor(max_workers=6) as pool:
        for key, row, tape in batch(folder, pool, reverse):
            rows[key] = row
            for label, array in tape.items():
                parts.setdefault(label, []).append(array)
            if len(rows) % 256 == 0:
                print(len(rows), "settled", flush=True)
    if meta != pins(reverse):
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


def load(reverse=False):
    book, path = files(reverse)
    header = json.loads(gzip.decompress(book.read_bytes()))
    rows = header.pop("cases")
    names = list(cases(reverse))
    if not reverse:
        # Probe IDs N+j use the same draw stream N for the whole scan.
        names += [(f"{q}/probe{j}", q, N + j) for q in POLARITIES for j in range(STEPS)]
    if header != dict(**pins(reverse), file=packet.digest(path)) or list(rows) != [
        key for key, _, _ in names
    ]:
        raise ValueError("protocol")
    with np.load(path, allow_pickle=False) as stored:
        data = dict(stored)
    if any(len(v) != 2 * len(rows) for v in data.values()):
        raise ValueError("extra or missing record")
    for idx, (key, q, k) in enumerate(names):
        row = rows[key]
        if row["law"] != law.LAW or row["info"]["passes"] != 2:
            raise ValueError("law or duration")
        tape = {label: v[2 * idx : 2 * idx + 2] for label, v in data.items()}
        h = tape.pop("hand")
        runs.verify(row, tape, h)
        yield q, k, row["probe"], (row["info"], tape, h)


if __name__ == "__main__":
    if len(sys.argv) not in (2, 3) or (
        len(sys.argv) == 3 and sys.argv[2] != "--reverse"
    ):
        raise SystemExit("usage: cross COLLIDER [--reverse]")
    generate(Path(sys.argv[1]), len(sys.argv) == 3)
