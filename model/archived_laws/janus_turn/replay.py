"""Independently reproduce every stored Collider book digest from Python."""

from hashlib import sha256
import json
from multiprocessing import Pool

from . import law, mixture, trial


def local(task):
    level, seed, hand = task
    order = seed % 3
    return trial.canonical(law.record(level, law.settle(level, seed, hand, order=order)))


def verify(pool, spec, result, hand):
    level, start, count = spec
    assert (level, start, count) == (result["level"], result["first"], result["count"])
    tasks = ((level, seed, hand) for seed in range(start, start+count))
    digest = sha256()
    for line in pool.imap(local, tasks, chunksize=4):
        digest.update(line)
    if digest.hexdigest() != result["digest"]:
        raise ValueError(f"Different journal digest at {spec}, hand {hand}")
    print(level, start, count, hand, digest.hexdigest(), flush=True)


if __name__ == "__main__":
    runs = json.loads((trial.HERE / "results.json").read_text())["runs"]
    comparison = json.loads((trial.HERE / "mixture.json").read_text())
    with Pool(4) as pool:
        for i, spec in enumerate(trial.SERIES):
            for j, hand in enumerate((1, -1, 2)):
                row = runs[3*i+j]
                assert row["hand"] == hand
                verify(pool, spec, row, hand)
        for spec, result in zip(mixture.SERIES, comparison, strict=True):
            verify(pool, spec, result, 1)
