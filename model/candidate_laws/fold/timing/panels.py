"""Fresh questions through Fold's public interface. No direct state updates."""

from collections import Counter
from fractions import Fraction as Q
from functools import lru_cache
from hashlib import sha256
from itertools import product
from pathlib import Path
import json

from .. import architecture, law, play, run
from ..law import X, Y, Z

SIGNS = (-1, 1)
ANGLES = ((Q(3, 5), Q(4, 5)), (Q(-5, 13), Q(12, 13)))
HERE = Path(__file__).parent


def fixed(*q):
    return (), (q,)


def opportunity(offset):
    """Both questions see the first parity. The second uses its own parity too."""
    steps = []
    for arm, (cosine, sine) in enumerate(ANGLES):
        parity = (Z, None, X) if arm == 0 else (None, Z, X)
        steps.append(fixed(*parity))
        indices = (offset,) if arm == 0 else (offset, offset + 3)
        choices = []
        for answers in product(SIGNS, repeat=len(indices)):
            axis = (0, answers[-1] * sine, cosine) if answers[0] > 0 else Z
            choices.append((None, None, axis))
        steps.extend(((indices, tuple(choices)), fixed(None, None, Z)))
    return steps


def schedule(axis):
    steps = [step for i in range(4) for step in opportunity(6 * i)]
    return steps + [fixed(axis, None, None), fixed(None, axis, None)]


def read(signs):
    """Separate the two terminal readings from the stratification key."""
    if len(signs) != 26 or not set(signs) <= set(SIGNS):
        raise ValueError("Incomplete comparison")
    corrected = list(signs[-2:])
    previous = 1
    for i in range(8):
        _, tilt, reset = signs[3 * i : 3 * i + 3]
        corrected[i % 2] *= previous * tilt
        previous = reset
    return tuple(corrected)


def group(signs):
    return sum(s > 0 for s in signs[:24:6])


def echo():
    for pair in ((Z, Z), *product((X, Y), repeat=2)):
        for labels in product(SIGNS, repeat=2):
            tips = tuple(law.scale(s, d) for s, d in zip(labels, pair, strict=True))
            for repeats in (1, 3, 0):
                if not repeats and pair == (Z, Z):
                    continue
                terminal = [fixed(pair[0], None), fixed(None, pair[1])]
                prefix = (
                    [fixed(Z, Z)] * repeats
                    if repeats
                    else [fixed(Z, None), fixed(None, Z)]
                )
                yield tips, prefix + terminal, labels, pair == (Z, Z), repeats


@lru_cache(maxsize=1)
def screens():
    return architecture.bind()


def delivered(size, seed, tips, script, reverse):
    packet = play.play(screens()[size], seed, tips, script, reverse)
    rows = run.pack((law.key, q, hist) for q, hist in packet)
    if len(rows) != len(script):
        raise ValueError("Missing pulse")
    signs = []
    for _, _, page in rows:
        a, b = page[0][1]
        assert a == b and len(page) == size and all(pair == (a, b) for _, pair in page)
        assert abs(a[0][12]) == 53
        signs.append(1 if a[0][12] > 0 else -1)
    return tuple(signs), sha256(run.encode(rows)).digest()


def batch(args):
    size, kind, part = args
    reverse = size == 80
    digest = sha256()
    counts = Counter()
    if kind == "echo":
        start = 382000000 if reverse else 381000000
        for index, (tips, script, labels, poles, repeats) in enumerate(echo()):
            for trial in range(4 * part, 4 * part + 4):
                signs, raw = delivered(
                    size, start + 32 * index + trial, tips, script, reverse
                )
                digest.update(raw)
                a, b = signs[-2:]
                ok = (a, b) == labels if poles else a * b == labels[0] * labels[1]
                counts[("Z" if poles else "T", repeats, int(ok))] += 1
    else:
        start = 384000000 if reverse else 383000000
        scripts = (schedule(X), schedule(Y))
        for i in range(96 * part, 96 * part + 96):
            signs, raw = delivered(size, start + i, (X, X, Z), scripts[i % 2], reverse)
            digest.update(raw)
            counts[group(signs), i % 2, *read(signs)] += 1
    return size, kind, counts, digest.digest()


def generate(workers):
    from concurrent.futures import ProcessPoolExecutor

    tasks = [
        (size, kind, part)
        for size in (20, 80)
        for kind in ("echo", "hands")
        for part in range(8 if kind == "echo" else 32)
    ]
    counters = {}
    hashes = {}
    with ProcessPoolExecutor(max_workers=workers) as pool:
        for size, kind, rows, digest in pool.map(batch, tasks):
            name = f"{size}/{kind}"
            counters.setdefault(name, Counter()).update(rows)
            hashes.setdefault(name, sha256()).update(digest)
    return {
        name: dict(
            digest=hashes[name].hexdigest(),
            counts=[[*k, v] for k, v in sorted(rows.items())],
        )
        for name, rows in counters.items()
    }


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=2)
    parser.add_argument("--out", type=Path)
    args = parser.parse_args()
    if not __debug__:
        raise RuntimeError("Enable replay checks")
    results = generate(args.workers)
    if args.out:
        with args.out.open("x") as f:
            for name, r in results.items():
                print(json.dumps([name, r], separators=(",", ":")), file=f)
    else:
        assert results == dict(
            map(json.loads, (HERE / "counts.jsonl").read_text().splitlines())
        )
        print("All Fold panels agree")
