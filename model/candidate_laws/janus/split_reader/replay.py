"""Replay the disclosed rows first, then compare the frozen table with new books."""

from hashlib import sha256
import json
from pathlib import Path
import sys

from .. import law, network
from ..fields.readings import decode
from .blind import calibrate, disclose, score
from .splits import port_table


def native(seed):
    pages, logs, _, _ = law.run(1, law.opening(80, seed))
    assert logs[0][-1] == logs[79][-1]
    seals = [logs[0][-1][i] for i in range(80)]
    obs = [[[page.q, page.w] for page in own] for own, _ in seals]
    return network.digest(pages, logs), obs


def read(path, first, n):
    books = []
    digest = sha256()
    for seed, line in enumerate(Path(path).read_bytes().splitlines(), first):
        index, signature, obs = json.loads(line)
        if seed != index or len(obs) != 80 or any(len(triple) != 3 for triple in obs):
            raise ValueError(f"Unexpected book {seed}")
        if seed in (first, first+n-1) and (signature, obs) != native(seed):
            raise ValueError(f"Bad replay of book {seed}")
        digest.update(line + b"\n")
        books.append(obs)
    if len(books) != n:
        raise ValueError("Unexpected book count")
    return digest.hexdigest(), books


def forecast(pilot, path):
    _, logs, _, _ = law.run(1, law.opening(80, 2012), order=2)
    seals = [logs[0][-1][i] for i in range(80)]
    dist = port_table(decode(seals))
    initial, old = read(pilot, 44070000, 256)
    counts, _, tables = disclose(dist, old, (0, 1, 2))
    if len(tables) != 8 or counts[1, 2] != [284, -284]:
        raise ValueError("Original calibration mismatch")
    digest, books = read(path, 44071000, 256)
    return dict(first_digest=initial, digest=digest, **calibrate(dist, books))


def compare(frozen, path):
    digest, books = read(path, 44080000, 512)
    return dict(digest=digest, **score(frozen, books))


if __name__ == "__main__":
    mode, first, second = sys.argv[1:]
    if mode == "freeze":
        result = forecast(first, second)
    elif mode == "score":
        result = compare(json.loads(Path(first).read_text()), second)
    else:
        raise ValueError("Choose freeze or score")
    print(json.dumps(result, sort_keys=True))
