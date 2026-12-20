"""Third analyser control with the same preparation and independent bisections."""

from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import sys
from unittest.mock import patch
import numpy as np

from ....unison_reply import packet
from . import runs

HERE = runs.HERE
TRAIN = (HERE / "third_receipts.json", HERE / "third.npz")
TEST = (HERE / "third_fourth_receipts.json", HERE / "third_fourth.npz")


def groups(test):
    for j in (3,) if test else (0, 1, 2):
        yield 1, j


def cases(test):
    for setting, j in groups(test):
        yield from runs.series(setting, j)


def pins(test):
    return dict(
        previous=runs.pins(True),
        receipt=packet.digest(runs.TEST[0]),
        driver=packet.digest(Path(__file__)),
        plan=packet.digest(HERE / "THIRD_PLAN.md"),
        training=packet.digest(TRAIN[0]) if test else None,
    )


def batch(job):
    with patch.object(runs, "SHIFT", np.pi / 2):
        return runs.batch(job)


def brackets(test):
    verified = list(load(test))
    with patch.multiple(
        runs,
        SHIFT=np.pi / 2,
        cases=cases,
        load=lambda _: iter(verified),
        TRAIN=TRAIN,
        TEST=TEST,
    ):
        return runs.brackets(test)


def generate(repo, test):
    pin = pins(test)
    rows, arrays = {}, {}
    with packet.collider(repo) as folder, ProcessPoolExecutor(max_workers=3) as pool:
        for group in pool.map(batch, [(folder, g) for g in groups(test)]):
            for key, row, arm in group:
                rows[key] = row
                arrays.update({key + "_" + field: x for field, x in arm.items()})
    if pins(test) != pin:
        raise ValueError("changed inputs")
    packet.save(*(TEST if test else TRAIN), dict(**pin, cases=rows), arrays)
    print(len(rows), sum(r["writes"] for r in rows.values()), "writes")


def load(test):
    yield from runs.archive.deliveries(
        *(TEST if test else TRAIN), pins(test), cases(test)
    )


if __name__ == "__main__":
    generate(Path(sys.argv[1]), {"scan": False, "fourth": True}[sys.argv[2]])
