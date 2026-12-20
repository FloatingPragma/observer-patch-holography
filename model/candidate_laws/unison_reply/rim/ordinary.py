"""Rerun each eligible comparison from initialization with one other detector input."""

from concurrent.futures import ProcessPoolExecutor
import json
from pathlib import Path
import sys
from types import SimpleNamespace
from unittest.mock import patch

import numpy as np

from .. import law, packet, records
from ..crossing import reserve

HERE = Path(__file__).parent
BOOK = HERE / "ordinary_receipts.json"
DATA = HERE / "ordinary.npz"


class Inputs:
    def __init__(self, job):
        self.job = job
        self.seen = []
        self.random = SimpleNamespace(default_rng=self.start)

    def __getattr__(self, key):
        return getattr(np, key)

    def start(self, seed):
        rng = np.random.default_rng(seed)
        key, a, site, sizes, index, value = self.job
        if seed == int(key):
            return rng
        if seed != [int(key), 638]:
            raise ValueError("unexpected source")
        self.seen.append([])
        mask = self.seen[-1]

        class Detector:
            def random(self, size):
                u = rng.random(size)
                mask.append(size)
                if len(mask) == a + 1:
                    if mask != sizes:
                        raise ValueError(f"changed detector mask at {site}")
                    u[index] = value
                return u

        return Detector()


def jobs():
    for key, pair in reserve.load():
        h = pair["reply"][2]
        for a, s in zip(*np.nonzero(h[:-1])):
            i = np.flatnonzero(h[a]).tolist().index(s)
            sizes = np.count_nonzero(h[: a + 1], axis=1).tolist()
            x = 2.0**-20
            yield (key, int(a), int(s), sizes, i, x if h[a, s] < 0 else 1 - x)


def name(job):
    seed, a, s = job[:3]
    return f"{seed}-{a + 1:02d}-{s:02d}"


def execute(work):
    base, job = work
    inputs = Inputs(job)
    with patch.object(law, "np", inputs):
        row, arr = packet.settle(base, int(job[0]))
    if (
        len(inputs.seen) != 2
        or inputs.seen[0] != inputs.seen[1]
        or len(inputs.seen[0]) < job[1] + 1
    ):
        raise ValueError("failed replay")
    return row, arr


def pins():
    return dict(
        **packet.pin(),
        source=packet.digest(reserve.BOOK),
        design=packet.digest(HERE / "ORDINARY.md"),
        prior=packet.digest(HERE / "survey.json"),
        runner=packet.digest(packet.HERE / "packet.py"),
        driver=packet.digest(Path(__file__)),
    )


def generate(repo):
    cases = {}
    arrays = {}
    tasks = list(jobs())
    with packet.collider(repo) as base, ProcessPoolExecutor(max_workers=3) as pool:
        for j, (job, (r, arr)) in enumerate(
            zip(tasks, pool.map(execute, [(base, k) for k in tasks]), strict=True), 1
        ):
            label = name(job)
            cases[label] = dict(**r, slot=job[-2], draw=job[-1])
            arrays.update({label + "_" + k: v for k, v in arr.items()})
            if j % 25 == 0:
                print(j, "completed", flush=True)
    packet.save(BOOK, DATA, dict(**pins(), cases=cases), arrays)


def load():
    book = json.loads(BOOK.read_bytes())
    cases = book.pop("cases")
    tasks = list(jobs())
    if book != dict(**pins(), file=packet.digest(DATA)) or set(cases) != {
        name(job) for job in tasks
    }:
        raise ValueError("changed experiment")
    refs = {key: pair["reply"] for key, pair in reserve.load()}
    with np.load(DATA, allow_pickle=False) as f:
        for job in tasks:
            k = name(job)
            row = cases[k]
            i, t, h = packet.unpack(f, k)
            if (
                i["passes"] != row["writes"]
                or row["law"] != law.LAW
                or [s["receiver"] for s in row["seals"]] != [0, 19]
                or row["seals"][0]["active_sha256"] != row["seals"][1]["active_sha256"]
                or (row["slot"], row["draw"]) != job[-2:]
            ):
                raise ValueError("delivery")
            records.verify(i, t, h)
            yield job, refs[job[0]], (i, t, h)


if __name__ == "__main__":
    generate(Path(sys.argv[1]))
