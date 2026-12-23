"""Read the response form from the same two public comparisons on each pair."""

from concurrent.futures import ProcessPoolExecutor
from hashlib import sha256
from itertools import product
from math import log, sqrt
from pathlib import Path
import json

from .service import X, Y, Z, SIGNS, fixed
from .source import observe, screens
from .. import play, run, law

FILE = Path(__file__).with_name("pairs.json")
N = 8192
WORDS = tuple(product(SIGNS, repeat=4))


def settings(i, j):
    tips = tuple(Y if k == 0 else X for k in (i, j))
    return tips, (
        fixed(law.axes[i], None),
        fixed(None, law.axes[j]),
        fixed(X, X),
        fixed(Z, Z),
    )


def settle(g, seed, op, reverse):
    issued = play.play(g, seed, *op, reverse)
    rows = run.pack((law.key, q, hist) for q, hist in issued)
    return observe(rows, len(g.mesh[3])), sha256(run.encode(rows)).digest()


def batch(args):
    size, i, j, part = args
    start = (490000000 if size == 20 else 500000000) + N * (3 * i + j) + part * 256
    ops = settings(i, j)
    digest = sha256()
    g = screens()[size]
    counts = [0] * 16
    for seed in range(start, start + 256):
        signs, raw = settle(g, seed, ops, size == 80)
        if seed == start:
            assert settle(g, seed, ops, size != 80) == (signs, raw)
        counts[WORDS.index(signs)] += 1
        digest.update(raw)
    return str(size), 3 * i + j, counts, digest.digest()


def collect(workers):
    data = {}
    hashes = {}
    with ProcessPoolExecutor(max_workers=workers) as pool:
        jobs = product((20, 80), range(3), range(3), range(N // 256))
        for size, index, row, digest in pool.map(batch, jobs):
            table = data.setdefault(size, [[0] * 16 for _ in range(9)])
            for j, n in enumerate(row):
                table[index][j] += n
            hashes.setdefault(size, sha256()).update(digest)
    return {
        size: dict(counts=table, digest=hashes[size].hexdigest())
        for size, table in data.items()
    }


def entry(table, i, j):
    row = table[3 * max(0, i - 1) + max(0, j - 1)]
    return (
        4
        * sum(
            n * (a if i else 1) * (b if j else 1)
            for n, (a, b, c, d) in zip(row, WORDS, strict=True)
            if c == d == -1
        )
        / sum(row)
    )


def matrix(table):
    return [[entry(table, i, j) for j in range(4)] for i in range(4)]


def margin(rows):
    radius = sqrt(32 * log(6400) / N)
    return min(
        (1 if i == 0 else -1) * row[i]
        - sum(abs(v) for j, v in enumerate(row) if i != j)
        - 4 * radius
        for i, row in enumerate(rows)
    )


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
        rows = matrix(record["counts"])
        print(size, margin(rows), [[round(x, 4) for x in row] for row in rows])
