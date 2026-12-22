"""Condition opening labels and ballots, then run every Thread service to consent."""

from concurrent.futures import ProcessPoolExecutor
from contextlib import contextmanager
from hashlib import sha256
import json
from pathlib import Path
from subprocess import check_output
import sys
from tempfile import TemporaryDirectory
from types import SimpleNamespace
from unittest.mock import patch

import numpy as np

from ...chime import sphere, memory
from ...unison import versions
from ...unison_shuttle import law as shuttle
from .. import law, run
from ..payment.run import check_replay

HERE = Path(__file__).parent
PLAN = "71d17119956f40518cc78e8dde86c8797c6788ce162c69592f78ea4c64cbe604"
HELD = tuple(range(1581001, 1581009))
FREE = tuple(range(1581101, 1581105))
ARMS = ("pp", "pm", "mp", "mm", "flip")
digest = run.booking.digest
BOOK = {f"{seed}-{arm}": (seed, arm) for seed in HELD + FREE for arm in ARMS}


def design():
    faces = sphere.sphere(1)
    info = dict(level=1, faces=faces.tolist(), neighbors=sphere.adjacency(faces))
    side, _, slot, _ = memory.chart(info)
    pairs = np.empty((len(side), 2), int)
    for h, row in enumerate(info["neighbors"]):
        for i, k in enumerate(row):
            pairs[slot[h, i]] = sorted((h, k))
    a, b = pairs.T
    inside = np.stack([np.any(faces == k, axis=1) for k in (4, 7)]).astype(int)
    pattern = inside[:, a] - inside[:, b]
    ends = pairs[np.any(pattern != 0, axis=0)]
    if ends.shape != (10, 2) or len(np.unique(ends)) != 20 or np.any(ends < 2):
        raise ValueError("not a pair of disjoint matching cuts")
    cls = np.zeros(len(faces), int)
    cls[ends.ravel()] = 2
    cls[inside.any(axis=0)] = 1
    return pairs, pattern, cls


def source(pattern, arm):
    if arm not in ARMS:
        raise ValueError("unknown treatment")
    if arm == "flip":
        out = pattern.sum(0)
        out[np.flatnonzero(pattern[1])[0]] *= -1
        return out
    return np.array([1 if a == "p" else -1 for a in arm]) @ pattern


def held_orders(t, pairs):
    a, b = pairs.T
    rule = np.zeros(len(a), int)
    # On an odd deal the unit goes to the larger offer.
    for site, sign in ((0, 1), (1, -1)):
        rule[a == site] = sign
        rule[b == site] = -sign
    if t >= 20:
        rule[a == 3] = 1
        rule[b == 3] = -1
    return rule


@contextmanager
def prepare(seed, arm, magnitudes=None):
    pairs, pattern, cls = design()
    q = source(pattern, arm)
    a, b = pairs[q != 0].T
    inside = q[q != 0]
    gen = None

    class Opening(np.random.Generator):
        stage = 0
        active_writes = 0

        def integers(self, *args, **kwargs):
            draws = super().integers(*args, **kwargs)
            if self.stage or args != (7,) or kwargs != {"size": 80}:
                raise ValueError("unplanned opening")
            self.stage = 1
            if seed in HELD:
                draws.fill(1)
                draws[0], draws[1] = 6, 0
            draws[a] = np.where(inside == 1, 0, 6)
            draws[b] = np.where(inside == 1, 6, 0)
            return draws

        def permutation(self, n):
            if self.stage != 1 or n != 80:
                raise ValueError("unplanned ballots")
            self.stage = 2
            raw = super().permutation(n)
            order = np.lexsort((raw, cls))
            return np.argsort(order)

        def normal(self, *, size):
            draw = super().normal(size=size)
            if self.stage != 2:
                raise ValueError("wrong stream")
            if size == (2, len(pairs)):
                if seed in HELD:
                    rule = held_orders(self.active_writes, pairs)
                    swap = (rule != 0) & ((draw[0] > draw[1]) != (rule > 0))
                    draw[:, swap] = draw[::-1, swap].copy()
                if magnitudes is not None and self.active_writes + 1 in magnitudes:
                    edge, value = magnitudes[self.active_writes + 1]
                    a0, b0 = draw[:, edge]
                    half = np.copysign(value / np.sqrt(2), a0 - b0)
                    mean = (a0 + b0) / 2
                    draw[:, edge] = mean + half, mean - half
                self.active_writes += 1
            elif size not in ((42, 4), len(pairs)):
                raise ValueError("unplanned noise")
            return draw

    def start(value):
        nonlocal gen
        if gen is not None or value != seed:
            raise ValueError("unexpected random stream")
        gen = Opening(np.random.default_rng(value).bit_generator)
        # Restore NumPy before the separate source of actual hand answers.
        shuttle.np = np
        return gen

    with patch.object(
        shuttle, "np", SimpleNamespace(random=SimpleNamespace(default_rng=start))
    ):
        yield
        if gen is None or gen.stage != 2 or not gen.active_writes:
            raise ValueError("missing opening")


def execute(seed, arm, kernel=None, magnitudes=None):
    with versions.active_reads(law.trigger), prepare(seed, arm, magnitudes):
        if kernel is None:
            sample = shuttle.simulate(1, seed, 0, late=True)
        else:
            sample = shuttle.settle(1, seed, kernel)
    return law._tag(*sample)


def one(job):
    base, root, key = job
    seed, arm = BOOK[key]
    sample = execute(seed, arm, base)
    check_replay(sample, execute(seed, arm))
    seals = run.check_copies(*sample)
    info, tape, book = sample
    dest = root / key
    dest.mkdir()
    (dest / "home.json").write_text(
        json.dumps(info, sort_keys=True, separators=(",", ":")) + "\n"
    )
    np.savez_compressed(dest / "pass.npz", **tape)
    np.savez_compressed(dest / "versions.npz", **book)
    return key, dict(
        writes=info["passes"],
        strict=info["strict_repairs"],
        seals=seals,
        files={f: digest(dest / f) for f in run.booking.FILES},
    )


def pin():
    if digest(HERE / "PLAN.md") != PLAN:
        raise ValueError("changed protocol")
    return dict(plan=PLAN, kernel_sha256=run.KERNEL_HASH, collider=run.booking.KERNEL)


def generate(repo, root):
    kernel = check_output(
        ["git", "-C", repo, "show", run.booking.KERNEL + ":" + run.KERNEL_FILE]
    )
    if sha256(kernel).hexdigest() != run.KERNEL_HASH:
        raise ValueError("wrong Collider")
    meta = pin()
    root.mkdir(parents=True, exist_ok=False)
    with TemporaryDirectory() as tmp:
        base = Path(tmp)
        (base / run.KERNEL_FILE).parent.mkdir(parents=True)
        (base / run.KERNEL_FILE).write_bytes(kernel)
        (base / "package.json").write_text('{"type":"module"}')
        with ProcessPoolExecutor(max_workers=3) as pool:
            cases = dict(pool.map(one, [(base, root, key) for key in BOOK]))
    (root / "manifest.json").write_text(
        json.dumps(dict(**meta, cases=cases), indent=1) + "\n"
    )


if __name__ == "__main__":
    generate(Path(sys.argv[1]), Path(sys.argv[2]))
