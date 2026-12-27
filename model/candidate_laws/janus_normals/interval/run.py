"""Run two independent settlements per seed. The reader receives only the final book."""

from collections import Counter
from hashlib import sha256
import json
from multiprocessing import Pool
from pathlib import Path
import sys

from . import law
from ..readout import signed
from ..rotor import measure, rate
from ...janus import network

HERE = Path(__file__).parent
PANELS = [(0, 61300000, 16384), (1, 61400000, 4096)]


def calibrate(book, possible, counts):
    first = [signed(p[0]) for p in book]
    for j, (opening, middle, final) in enumerate(book):
        forbidden = network.opp[signed(middle)]
        possible[j] = {i for i in possible[j] if first[i] != forbidden}
        counts[opening[3], middle[3], final[3]] += 1


def resolve(possible):
    if any(len(s) != 1 for s in possible):
        raise ValueError("No unique source")
    return [next(iter(s)) for s in possible]


def read(book, sources, counts):
    for i, (opening, middle, final) in zip(sources, book, strict=True):
        u, r = signed(book[i][0]), signed(middle)
        q, w, x, y = final
        if r == network.opp[u] or x*y != w:
            raise ValueError("Inconsistent report")
        counts[opening[3], middle[3], *rate.contrast(u, r, q), y, w] += 1


def panel(root, pool, level, first, n, sources=None):
    digest = sha256()
    counts = Counter()
    size = 20*4**level
    possible = [set(range(size)) for _ in range(size)]
    caps = polls = 0
    runs = measure.verified(root, pool, level, first, n, law.install, law.replay)
    for seed, (line, book) in zip(range(first, first+n), runs, strict=True):
        index, _, _, audit = json.loads(line)
        if seed != index or len(book) != size or len(audit) != size:
            raise ValueError("Changed panel")
        digest.update(line+b"\n")
        for hit, count in audit:
            caps += hit
            polls += count
        if sources is None:
            calibrate(book, possible, counts)
        else:
            read(book, sources, counts)
    return dict(level=level, first=first, n=n, digest=digest.hexdigest(),
                caps=caps, polls=polls, sources=resolve(possible) if sources is None else sources,
                rows=[[*key, value] for key, value in sorted(counts.items())])


def panels(root, workers):
    with Pool(workers) as pool:
        for level, first, n in PANELS:
            training = panel(root, pool, level, first, n)
            yield training
            yield panel(root, pool, level, first+n, n, training["sources"])


def records():
    return [json.loads(line) for line in (HERE/"counts.jsonl").read_text().splitlines()]


if __name__ == "__main__":
    for result in panels(sys.argv[1], int(sys.argv[2])):
        print(json.dumps(result, separators=(",", ":")), flush=True)
