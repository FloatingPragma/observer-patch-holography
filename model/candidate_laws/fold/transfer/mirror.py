"""Fresh, independently seeded X-to-Z arm. Do not combine with the first cohort."""

from concurrent.futures import ProcessPoolExecutor
from hashlib import sha256
from itertools import product
from math import log1p
from pathlib import Path
import json

from . import boost

FILE = Path(__file__).with_name("mirror.json")
N = 8192


def batch(args):
    size, i = args
    start = (470000000 if size == 20 else 480000000) + i * 128
    digest = sha256()
    counts = [0] * 16
    for seed in range(start, start + 128):
        p = (size, seed, "mirror", boost.X, boost.Z)
        (q, s), raw = boost.release(*p, size == 80)
        if seed == start:
            assert boost.release(*p, size != 80) == ((q, s), raw)
        counts[2 * boost.CLASSES.index(q) + int(s > 0)] += 1
        digest.update(raw)
    return str(size), counts, digest.digest()


def collect(workers):
    data = {}
    hashes = {}
    with ProcessPoolExecutor(max_workers=workers) as pool:
        for size, row, digest in pool.map(batch, product((20, 80), range(N // 128))):
            totals = data.setdefault(size, [0] * 16)
            for i, n in enumerate(row):
                totals[i] += n
            hashes.setdefault(size, sha256()).update(digest)
    return {
        size: dict(counts=row, digest=hashes[size].hexdigest())
        for size, row in data.items()
    }


def score(row):
    d = 25424 / 54665
    return (row[0] + row[-2]) * log1p(-d) + (row[1] + row[-1]) * log1p(d)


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
        row = record["counts"]
        print(size, boost.closed(row), score(row))
