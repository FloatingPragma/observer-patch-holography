"""Read the number of positive comparisons from two final Fold signs."""

from concurrent.futures import ProcessPoolExecutor
from functools import lru_cache
from hashlib import sha256
from itertools import product
from math import prod
from pathlib import Path
import json

from .. import architecture, law, play, run
from .service import INPUT, SIGNS, X, Y, Z, fixed

ARMS = ((False, False), (True, False), (False, True), (True, True))
FILE = Path(__file__).with_name("dial.json")
OPENINGS = (0, 9, 18)
HANDS = (0, 0, 1) * 3


def data_question(hand, direction, helper=None):
    return law.replace((None, None, helper), hand, direction)


@lru_cache(maxsize=4)
def programme(fast_cut, slow_cut):
    script = []
    corrections = [[], []]
    for j, hand in enumerate(HANDS):
        parity = len(script)
        trigger = OPENINGS[j // 3]
        script.append(fixed(*data_question(hand, Z, X)))
        indices = (trigger,) if trigger == parity else (trigger, parity)
        settings = tuple(
            (None, None, law.scale(row[-1], Y) if row[0] > 0 else Z)
            for row in product(SIGNS, repeat=len(indices))
        )
        script.append((indices, settings))
        script.append(fixed(None, None, Z))
        if parity:
            corrections[hand].append(parity - 1)
        corrections[hand].append(parity + 1)
    for hand, cut in enumerate((fast_cut, slow_cut)):
        script.append(fixed(*data_question(hand, Z)) if cut else fixed(None, None, Z))

    # Neither signs used to trigger advances nor cut answers may switch the reader.
    for hand in (0, 1):
        inputs = tuple(corrections[hand])
        if hand:
            inputs = inputs + (len(script) - 1,)
        choices = []
        for row in product(SIGNS, repeat=len(inputs)):
            axis = Y if hand and row[-1] < 0 else X
            mask = prod(row[:-1] if hand else row)
            choices.append(data_question(hand, law.scale(mask, axis)))
        script.append((inputs, tuple(choices)))
    return tuple(script)


def decode(fast, slow):
    if fast not in SIGNS or slow not in SIGNS:
        raise ValueError("Both terminal signs required")
    return int(fast < 0) + 2 * int(slow < 0)


def record(g, seed, arm, reverse):
    issued = play.play(g, seed, INPUT, programme(*arm), reverse)
    rows = run.pack((law.key, q, hist) for q, hist in issued)
    assert len(rows) == 31
    signs = []
    for _, _, page in rows:
        a, b = page[0][1]
        assert a == b and len(page) == len(g.mesh[3])
        assert all(pair == (a, b) for _, pair in page)
        assert abs(a[0][12]) == 53
        signs.append(a[0][12] // 53)
    guess = decode(*signs[-2:])
    actual = sum(signs[i] > 0 for i in OPENINGS)
    return actual, guess, sha256(run.encode(rows)).digest()


@lru_cache(maxsize=1)
def screens():
    return architecture.bind()


def batch(args):
    size, i, block = args
    start = (396000000 if size == 20 else 397000000) + 512 * i + 64 * block
    g = screens()[size]
    digest = sha256()
    cells = [[0] * 4 for _ in range(4)]
    for j in range(64):
        n, k, data = record(g, start + j, ARMS[i], size == 80)
        if j == 0:
            assert (n, k, data) == record(g, start + j, ARMS[i], size != 80)
        cells[n][k] += 1
        digest.update(data)
    return str(size), i, cells, digest.digest()


def collect(workers):
    data = {}
    hashes = {}
    with ProcessPoolExecutor(max_workers=workers) as pool:
        for size, i, counts, digest in pool.map(
            batch, product((20, 80), range(4), range(8))
        ):
            if size not in data:
                data[size] = [[[0] * 4 for _ in range(4)] for _ in ARMS]
                hashes[size] = sha256()
            for a, b in product(range(4), repeat=2):
                data[size][i][a][b] += counts[a][b]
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
    for size, receipt in reports.items():
        print(
            size,
            receipt["counts"][0],
            [sum(row[i] for i, row in enumerate(table)) for table in receipt["counts"]],
        )
