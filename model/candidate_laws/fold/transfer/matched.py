"""Additional arms with equal question counts and identical helper preparation."""

import argparse
from concurrent.futures import ProcessPoolExecutor
from functools import lru_cache
from hashlib import sha256
from itertools import product
import json
from pathlib import Path

from .service import ARMS, SIGNS, architecture, frames, read, reports, script

FILE = Path(__file__).with_name("matched.json")
KEYS = list(product(SIGNS, repeat=4))
screens = lru_cache(maxsize=1)(architecture.bind)


def batch(args):
    size, i, block = args
    questions = script(ARMS[i], frames()[0], matched=True)
    assert len(questions) == 9
    start = (393000000 if size == 20 else 394000000) + 2048 * i + block * 256
    g = screens()[size]
    digest = sha256()
    cells = [0] * 16
    for j in range(256):
        report, raw = reports(g, start + j, questions, size == 80)
        if j == 0:
            assert (report, raw) == reports(g, start + j, questions, size != 80)
        cells[KEYS.index(report)] += 1
        digest.update(raw)
    return str(size), ARMS[i], cells, digest.digest()


def collect(workers):
    data = {}
    hashes = {}
    with ProcessPoolExecutor(max_workers=workers) as pool:
        for size, arm, cells, digest in pool.map(
            batch, product((20, 80), range(8), range(8))
        ):
            table = data.setdefault(size, {}).setdefault(arm, [0] * 16)
            for i, n in enumerate(cells):
                table[i] += n
            hashes.setdefault(size, sha256()).update(digest)
    return {
        size: dict(counts=table, digest=hashes[size].hexdigest())
        for size, table in data.items()
    }


def products(table):
    return {
        arm: sum(n for n, signs in zip(cells, KEYS, strict=True) if read(*signs) == 1)
        for arm, cells in table.items()
    }


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable replay checks")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=2)
    result = collect(parser.parse_args().workers)
    if FILE.exists():
        assert json.loads(FILE.read_text()) == result
    else:
        with FILE.open("x") as f:
            print(json.dumps(result, indent=2), file=f)
    for size, record in result.items():
        p = products(record["counts"])
        print(size, p, p["X"] + p["Y"] + p["Z"] - 2 * p["XY"])
