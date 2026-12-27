"""Check every series digest on independent Python schedules, in seed order."""

from hashlib import sha256
import json
from multiprocessing import Pool
import sys

from . import law, reader, trial


def local(task):
    level, seed, rule = task
    books = law.settle(level, seed, rule, order=seed % 3)
    return trial.canonical(law.turn.record(level, books))


def verify(jobs):
    recorded = json.loads((trial.HERE / "results.json").read_text())
    specs = [(*spec, rule) for spec in trial.SERIES for rule in reader.RULES]
    with Pool(jobs) as pool:
        for spec, row in zip(specs, recorded["runs"], strict=True):
            if spec != tuple(row[k] for k in ("level", "first", "count", "rule")):
                raise ValueError("Unexpected series")
            level, start, count, rule = spec
            digest = sha256()
            tasks = ((level, seed, rule) for seed in range(start, start+count))
            for line in pool.imap(local, tasks, chunksize=4):
                digest.update(line)
            if digest.hexdigest() != row["digest"]:
                raise ValueError(f"Different journal digest at {spec}")
            print(*spec, digest.hexdigest(), flush=True)


if __name__ == "__main__":
    verify(int(sys.argv[1]) if len(sys.argv) > 1 else 4)
