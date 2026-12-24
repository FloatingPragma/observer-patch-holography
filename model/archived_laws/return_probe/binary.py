"""Exercise the affine measurement using signs alone on the two prepared filters."""

from concurrent.futures import ProcessPoolExecutor
from hashlib import sha256
import json
from pathlib import Path
from random import Random

from flint import arb, ctx

from ..return_vote import law, run
from ..return_vote.law import dot
from . import biased, hardware


def sign(value):
    """0 signals insufficient precision. It never counts as an answer."""
    return 1 if value > 0 else -1 if value < 0 else 0


def port(command):
    def bit(probe):
        return sign(dot(law.unit_axes()[command[0]], probe) * command[1])

    return bit


def choose(first, second, a, b):
    """Compare two unit probes, then expose the more strongly coupled one."""
    xy = list(zip(a, b, strict=True))
    diff = first(tuple(x - y for x, y in xy))
    total = first(tuple(x + y for x, y in xy))
    if not diff or not total:
        return None
    r = a if diff == total else b
    x, y = first(r), second(r)
    if x and y:
        return x == y
    return None


def circle(w):
    # Choose any nonparallel reference. This convention involves the probe only.
    j = min(range(3), key=lambda i: abs(float(w[i])))
    x = biased.normalized(tuple(int(i == j) - w[i] * w[j] for i in range(3)))
    y = tuple(w[i - 2] * x[i - 1] - w[i - 1] * x[i - 2] for i in range(3))
    return x, y


def threshold(bit, m, offset, h):
    """Certify one side of the cap with a finite polygon of sign probes."""
    if offset.is_zero():
        return bit(m)
    orientation = -sign(offset)
    if not orientation:
        return 0
    w = biased.normalized(tuple(orientation * component for component in m))
    x, y = circle(w)
    t = abs(offset)
    n = 4
    while n <= 4 * ctx.prec:
        inner = t / (arb.pi() / n).cos()
        pass_all = True
        for j in range(n):
            angle = 2 * arb.pi() * j / n
            c, s = angle.cos(), angle.sin()
            v = tuple(a * c + b * s for a, b in zip(x, y, strict=True))
            if bit(tuple(h * a + t * b for a, b in zip(w, v, strict=True))) < 0:
                return -orientation
            if pass_all:
                pass_all = (
                    bit(tuple(h * a + inner * b for a, b in zip(w, v, strict=True))) > 0
                )
        if pass_all:
            return orientation
        n *= 2
    # More bits allow both a tighter interval and a finer angular mesh.
    return 0


def tilted(first, beam, row):
    x, y, z, d, c = row
    a, b, r = c * dot(x, beam), -c * dot(y, beam), dot(z, beam)
    m = tuple(a * i + b * j + r * k for i, j, k in zip(x, y, z, strict=True))
    return threshold(first, m, d * r, c * dot(beam, beam).sqrt())


def compare(random, first, second):
    for a, b in hardware.balls(random):
        answer = choose(first, second, biased.normalized(a), biased.normalized(b))
        if answer is not None:
            return answer


def ask(random, left, right, swap):
    while True:
        index = random.randrange(3)
        if index != 2 and random.randrange(5) < 3:
            if not compare(
                random, left, lambda beam: sign(dot(biased.frame(swap, index)[2], beam))
            ):
                continue
        elif not random.getrandbits(1):
            continue
        if compare(
            random, right, lambda beam: tilted(left, beam, biased.frame(swap, index))
        ):
            return index


class Binary(hardware.Probe):
    def measure(self, corner, left, right):
        stream = Random(f"bias/{self.seed}/{corner}")
        answer = ask(stream, port(left), port(right), swap=not self.rotate)
        return [(0, 1), (0, -1), (1, 1)][answer]


def rerun(seed):
    from .panel import TRANSVERSE, settled

    mesh, desk = law.issue(next(run.screens()))
    result = {}
    for arm in TRANSVERSE[1:]:
        data = settled(mesh, desk, seed, arm, alternative=Binary)
        raw = (
            json.dumps(run.archive(data), sort_keys=True, separators=(",", ":")) + "\n"
        ).encode()
        result[arm] = sha256(raw).hexdigest()
    return seed, result


def audit(root, workers=4):
    from .panel import NEXT

    expected = (root / "manifest.json").read_bytes()
    receipt = json.loads(Path(__file__).with_name("intermediate.json").read_bytes())
    if sha256(expected).hexdigest() != receipt["manifest"]:
        raise ValueError("unrecognized affine panel")
    original = json.loads(expected)
    with ProcessPoolExecutor(max_workers=workers) as pool:
        for seed, row in pool.map(rerun, NEXT):
            for arm, digest in row.items():
                if original[str(seed)][arm] != digest:
                    raise ValueError(f"changed delivery at {seed} {arm}")
    print("Both binary detectors match", len(NEXT), "bookings each")


if __name__ == "__main__":
    from argparse import ArgumentParser

    cli = ArgumentParser(description=__doc__)
    cli.add_argument("root", type=Path)
    opt = cli.parse_args()
    audit(opt.root)
