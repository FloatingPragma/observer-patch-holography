"""Run a two-filter memory around five actual contacts before the final comparison."""

from argparse import ArgumentParser
from concurrent.futures import ProcessPoolExecutor
from functools import lru_cache
import gzip
from hashlib import sha256
import json
from pathlib import Path
from random import Random

from flint import ctx

from ..return_vote import law, run
from ..return_vote.corner_spectrum.generate import setup
from ..return_probe import binary, read
from . import drive

SEEDS = {20: range(23230001, 23232049), 80: range(23233001, 23233513)}
RETURNS = (0, 19, 55)


def ask(random, u, v):
    """Use the same two independent sign tests per proposal as the later direction reader."""

    def bit(w):
        def test(r):
            if ctx.prec > drive.BITS:
                raise ArithmeticError("unresolved filter sign")
            return binary.sign(law.dot(r, w))

        return test

    while True:
        k = random.randrange(12)
        probe = binary.port((k, 1))
        if binary.compare(random, probe, bit(u)) and binary.compare(
            random, probe, bit(v)
        ):
            return (k, 1) if random.getrandbits(1) else (read.opposite[k], -1)


@lru_cache(maxsize=24)
def booking(size):
    mesh, desk, plans = setup(size)
    forward = {}
    for corner, (home, p, q, target) in plans.items():
        edges = {desk[k][0]: k for k in desk if k[0] == corner}
        keys = [target]
        for _ in range(4):
            keys.append(edges[desk[keys[-1]][1]])
        if len(set(keys)) != 5 or keys[2:4] != [p, q] or desk[p][1] != home:
            raise ValueError("unexpected wiring")
        frames = tuple(mesh[2][desk[k][1], corner] for k in keys)
        forward[corner] = tuple(keys), frames
    return forward


class Return:
    def __init__(self, size, seed, visits):
        self.paths = booking(size)
        self.seed = seed
        self.visits = visits

    def release(self, corner, forward, questions, signs):
        keys, frames = self.paths[corner]
        if any(forward[k] != keys[(i + 1) % 5] for i, k in enumerate(keys)):
            raise ValueError("broken path")
        target, right, p, _, left = keys

        def axis(k):
            return read.direction((questions[k], signs[k]))

        with ctx.workprec(drive.BITS):
            n = drive.directions()
            column = drive.encode(n[axis(left)], n[axis(right)])
            final = drive.circulate(column, axis(p), frames, self.visits)
            u, v = drive.decode(final)
        random = Random(f"read/{self.seed}/{corner}/{self.visits}")
        questions[target], signs[target] = ask(random, u, v)
        return True


def trial(size, seed, visits):
    mesh, desk, _ = setup(size)
    arm = Return(size, seed, visits)

    def settle(reverse):
        return law.run(
            mesh, desk, seed, reverse=reverse, instrument=arm, detector=drive.expose
        )

    return checked(mesh, desk, settle)


def checked(mesh, desk, settle):
    result, trace = settle(False)
    if (result, trace) != settle(True):
        raise ValueError("processing order affected result")
    inputs, history = result
    complete = law.read(history[0])
    if (
        set(history) != set(mesh[1])
        or set(inputs) != set(complete)
        or set(complete) != set(desk)
    ):
        raise ValueError("missing delivery")
    if any(law.read(page) != complete for page in history.values()):
        raise ValueError("disagreement")
    for addr, (authors, slots) in inputs.items():
        words = tuple(
            law.rechart(x, mesh[2][h, addr[0]], law.ports)
            for x, h in zip(slots, authors, strict=True)
        )
        if words != complete[addr] or words[0] != words[1] or words[0] == law.blank:
            raise ValueError("authors disagree")
    return run.archive(result)


def save(args):
    root, size, seed = args
    books = [trial(size, seed, n) for n in RETURNS]
    raw = (json.dumps(books, sort_keys=True, separators=(",", ":")) + "\n").encode()
    with (root / f"{seed}.json.gz").open("xb") as f:
        f.write(gzip.compress(raw, compresslevel=2, mtime=0))
    return seed, sha256(raw).hexdigest()


def generate(root, workers):
    if not __debug__ or workers < 1:
        raise ValueError("enable assertions and a worker")
    print("minimum rounding margin", drive.calibration()[1], flush=True)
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
