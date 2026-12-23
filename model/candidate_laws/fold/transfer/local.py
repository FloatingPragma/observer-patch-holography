"""Compare a single public preparation with its independently measured local norm."""

from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction as Q
from hashlib import sha256
from itertools import product
from pathlib import Path
import json

from .pairs import settle
from .service import X, Z, SIGNS, fixed
from .source import screens

FILE = Path(__file__).with_name("local.json")
N = 2048
TILTS = ((0, 1), (Q(3, 5), Q(4, 5)), (Q(4, 5), Q(3, 5)), (1, 0))


def settings(i, test):
    w, u = TILTS[i]
    d = (w, 0, u)
    if test == 4:
        return (X,) * 4, (
            fixed(Z, d, None, None),
            fixed(None, None, Z, d),
            fixed(X, None, X, None),
            fixed(Z, None, Z, None),
        )
    questions = [fixed(Z, d)]
    if test >= 2:
        questions.append(fixed(None, d))
    questions.append(fixed(X, (u, 0, -w)) if test % 2 else fixed(Z, None))
    return (X, X), tuple(questions)


def reader(test, signs):
    if test == 4:
        a, b, c, d = signs
        return int(c == -1 and a * b * d == -1)
    return signs[-1] if test % 2 else signs[0] * signs[-1]


def words(test):
    return tuple(product(SIGNS, repeat=(2, 2, 3, 3, 4)[test]))


def mean(test, counts):
    return Q(
        sum(
            n * reader(test, word) for n, word in zip(counts, words(test), strict=True)
        ),
        sum(counts),
    )


def batch(job):
    size, i, test, part = job
    start = (510000000 if size == 20 else 520000000) + (5 * i + test) * N + 128 * part
    g = screens()[size]
    ops = settings(i, test)
    labels = words(test)
    counts = [0] * len(labels)
    digest = sha256()
    for seed in range(start, start + 128):
        signs, raw = settle(g, seed, ops, size == 80)
        if seed == start:
            assert settle(g, seed, ops, size != 80) == (signs, raw)
        counts[labels.index(signs)] += 1
        digest.update(raw)
    return str(size), i, test, counts, digest.digest()


def collect(workers):
    data = {}
    hashes = {}
    with ProcessPoolExecutor(max_workers=workers) as pool:
        jobs = product((20, 80), range(4), range(5), range(N // 128))
        for size, i, test, row, digest in pool.map(batch, jobs):
            if size not in data:
                data[size] = [[[0] * len(words(k)) for k in range(5)] for _ in TILTS]
                hashes[size] = sha256()
            table = data[size][i][test]
            for j, n in enumerate(row):
                table[j] += n
            hashes[size].update(digest)
    return {
        size: dict(counts=table, digest=hashes[size].hexdigest())
        for size, table in data.items()
    }


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=2)
    if not __debug__:
        raise RuntimeError("Enable replay checks")
    reports = collect(parser.parse_args().workers)
    if FILE.exists():
        assert json.loads(FILE.read_text()) == reports
    else:
        with FILE.open("x") as f:
            print(json.dumps(reports, indent=2), file=f)
    for size, record in reports.items():
        for i, row in enumerate(record["counts"]):
            print(size, i, [round(float(mean(t, c)), 4) for t, c in enumerate(row)])
