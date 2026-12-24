"""Reproduce the two Fold surveys with every release reversed as a control."""

from argparse import ArgumentParser

from . import recover, sparse, panels
from .release import all_records

if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable custody checks")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=2)
    workers = parser.parse_args().workers
    for n in (20, 80):
        _, data = all_records(n)
        print(n, "surface", recover.grade(data), flush=True)
        print(n, "covers", sparse.collect(n, workers), flush=True)
        panels.execute(n, 0)
        print(n, "held", panels.execute(n, 1), flush=True)
