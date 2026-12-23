"""An addressed precommit measurement using only the two first directions as its setting."""

from argparse import ArgumentParser
from concurrent.futures import ProcessPoolExecutor
from functools import lru_cache
import gzip
from hashlib import sha256
import json
from pathlib import Path
from random import Random

from flint import arb, ctx

from ..return_vote import law, run
from . import biased, hardware, panel, read

SEEDS = range(23200001, 23224577)


@lru_cache(maxsize=1024)
def axes(i, j, precision):
    """Orient the geometric gate using the two committed controls."""
    if precision != ctx.prec:
        raise ArithmeticError("wrong precision")
    p, q = biased.vector((i, 1)), biased.vector((j, 1))
    c = (1 + law.dot(p, q)) / 2
    z = biased.normalized(tuple(a + b for a, b in zip(p, q, strict=True)))
    y = biased.normalized(tuple(a - b for a, b in zip(p, q, strict=True)))
    x = tuple(y[k - 2] * z[k - 1] - y[k - 1] * z[k - 2] for k in range(3))
    length = (36 * c + (1 - c) * (1 - c)).sqrt()
    d, b = 6 * c.sqrt() / length, (1 - c) / length
    return (
        (x, y, z, d, b),
        (y, x, tuple(-v for v in z), d, b),
        (x, z, tuple(-v for v in y), arb(0), arb(1)),
    )


def gate(random, i, j):
    """Refine the one actuator bias. This is independent of the test filters."""
    prefix = 0
    bits = 0
    while True:
        prefix = (prefix << 32) + random.getrandbits(32)
        bits += 32
        with ctx.workprec(bits + 64):
            d = axes(i, j, ctx.prec)[0][3]
            r = arb(2 * prefix + 1, 1) / (1 << (bits + 1))
            if r < d or r > d:
                return bool(r < d)


def polarizer(command):
    def projection(beam):
        return law.dot(biased.vector(command), beam)

    return projection


def ask(random, i, j, u, v):
    if i == j:
        return hardware.question(random, u, v, i, rotate=True)
    while True:
        k = random.randrange(3)
        if k != 2 and gate(random, i, j):
            if not hardware.agree(
                random, u, lambda beam: law.dot(axes(i, j, ctx.prec)[k][2], beam)
            ):
                continue
        elif not random.getrandbits(1):
            continue
        if hardware.agree(
            random, v, lambda beam: biased.affine(u, beam, axes(i, j, ctx.prec)[k])
        ):
            return (1, -1, 0)[k]


class Spectrometer(hardware.Probe):
    def release(self, corner, forward, questions, signs):
        _, left, target, right = self.wiring[corner]
        previous = next(k for k in forward if forward[k] == left)
        after = forward[right]
        if (
            forward[target] != right
            or forward[left] != target
            or forward[after] != previous
        ):
            raise ValueError("unexpected address cycle")

        def command(key):
            return questions[key], signs[key]

        i, j = read.direction(command(after)), read.direction(command(previous))
        stream = Random(f"spectral/{self.seed}/{corner}")
        answer = ask(stream, i, j, polarizer(command(left)), polarizer(command(right)))
        questions[target], signs[target] = (0, answer) if answer else (1, 1)
        return True


@lru_cache(maxsize=1)
def setup():
    return law.issue(next(run.screens()))


def generate(job):
    root, seed = job
    mesh, desk = setup()
    old = panel.settled(mesh, desk, seed, "ordinary")
    new = panel.settled(mesh, desk, seed, "direct", alternative=Spectrometer)
    payload = (
        json.dumps(
            [run.archive(old), run.archive(new)], sort_keys=True, separators=(",", ":")
        )
        + "\n"
    ).encode()
    with (root / f"{seed}.json.gz").open("xb") as f:
        f.write(gzip.compress(payload, compresslevel=2, mtime=0))
    return seed, sha256(payload).hexdigest()


def settle(root, workers):
    if not __debug__:
        raise ValueError("enable assertions")
    root.mkdir(exist_ok=False, parents=True)
    with ProcessPoolExecutor(max_workers=workers) as pool:
        reports = dict(
            pool.map(generate, [(root, seed) for seed in SEEDS], chunksize=8)
        )
    raw = (json.dumps(reports, indent=2, sort_keys=True) + "\n").encode()
    (root / "manifest.json").write_bytes(raw)
    print(len(reports), sha256(raw).hexdigest())


if __name__ == "__main__":
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("root", type=Path)
    cli.add_argument("--workers", type=int, default=4)
    args = cli.parse_args()
    settle(args.root, args.workers)
