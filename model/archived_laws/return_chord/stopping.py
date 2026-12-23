"""An autonomous stopping experiment. One memory crosses with the marked vote."""

from argparse import ArgumentParser
from concurrent.futures import ProcessPoolExecutor
from functools import lru_cache
import gzip
from hashlib import sha256
import json
from pathlib import Path
from random import Random

from flint import arb_mat, ctx
import numpy as np

from ..return_probe import read, release
from ..return_vote import law
from . import drive, run

SEEDS = {20: range(23240001, 23242049), 80: range(23243001, 23243513)}
ARMS = ("majority", "unanimous")


@lru_cache(maxsize=1)
def decoder():
    return {
        drive.expose(law.ports, s * np.eye(12)[i], law.P): (i, s)
        for i in law.ports
        for s in (-1, 1)
    }


def local(page, labels):
    def direction(slots):
        a, b = slots
        if a != b:
            raise ValueError("two different author readings")
        return read.direction(decoder()[tuple(map(tuple, a))])

    return {
        tuple(key): direction(labels[index])
        for _, changes in page
        for key, index in changes
    }


def unanimous(total):
    return abs(total) == 5


class Signal:
    def __init__(self, size, first, seed):
        self.seed = seed
        self.columns = {}
        self.links = {}
        self.start = {}
        with ctx.workprec(drive.BITS):
            axes = drive.directions()
            for a, (home, p, _, target) in run.setup(size)[2].items():
                inputs = local(first["journal"][home], first["slots"])
                keys, frames = run.booking(size)[a]
                left, right = keys[-1], keys[1]
                vec = drive.encode(axes[inputs[left]], axes[inputs[right]])
                last = frames[-1]
                self.columns[target] = arb_mat([[vec[k, 0]] for k in last])
                self.start[a] = target, last
                for i, key in enumerate(keys):
                    step = drive.transfer(inputs[p], frames[i - 1], frames[i])
                    self.links[key] = keys[(i + 1) % 5], step

    def handoff(self, origin, k, j):
        if origin in self.columns:
            expected, step = self.links[k]
            if j != expected:
                raise ValueError("other receiver")
            with ctx.workprec(drive.BITS):
                self.columns[origin] = step * self.columns[origin]

    def release(self, corner, forward, questions, signs):
        target, frame = self.start[corner]
        placed = self.columns.pop(target)
        with ctx.workprec(drive.BITS):
            marked = arb_mat([[placed[frame.index(k), 0]] for k in law.ports])
            u, v = drive.decode(marked)
        stream = Random(f"listen/{self.seed}/{corner}")
        axis, sign = run.ask(stream, u, v)
        rotation = release.alignment(questions[target], axis)
        reverse = signs[target] * sign
        for key in forward:
            questions[key] = rotation[questions[key]]
            signs[key] *= reverse
        return True


def trial(size, seed):
    mesh, desk, _ = run.setup(size)

    def prepare(reverse):
        return law.run(mesh, desk, seed, reverse=reverse, detector=drive.expose)

    first = run.checked(mesh, desk, prepare)

    def second(arm):
        def settle(reverse):
            listener = Signal(size, first, seed)
            out = law.run(
                mesh,
                desk,
                seed + 1000000,
                reverse=reverse,
                detector=drive.expose,
                instrument=listener,
                on_hop=listener.handoff,
                admit=unanimous if arm == "unanimous" else None,
            )
            if listener.columns:
                raise ValueError("an address did not answer")
            return out

        return run.checked(mesh, desk, settle)

    return [first] + [second(arm) for arm in ARMS]


def save(job):
    dest, size, seed = job
    raw = (
        json.dumps(trial(size, seed), sort_keys=True, separators=(",", ":")) + "\n"
    ).encode()
    with (dest / f"{seed}.json.gz").open("xb") as f:
        f.write(gzip.compress(raw, compresslevel=2, mtime=0))
    return seed, sha256(raw).hexdigest()


def generate(root, workers):
    if not __debug__ or workers < 1:
        raise ValueError("enable assertions and a worker")
    if decoder() != drive.calibration()[0]:
        raise ValueError("unapproved calibration")
    with ProcessPoolExecutor(max_workers=workers) as pool:
        for size, seeds in SEEDS.items():
            dest = root / str(size)
            dest.mkdir(parents=True, exist_ok=False)
            reports = dict(
                pool.map(save, [(dest, size, seed) for seed in seeds], chunksize=2)
            )
            payload = (json.dumps(reports, sort_keys=True, indent=2) + "\n").encode()
            (dest / "manifest.json").write_bytes(payload)
            print(size, len(reports), sha256(payload).hexdigest(), flush=True)


if __name__ == "__main__":
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("root", type=Path)
    cli.add_argument("--workers", type=int, default=4)
    opt = cli.parse_args()
    generate(opt.root, opt.workers)
