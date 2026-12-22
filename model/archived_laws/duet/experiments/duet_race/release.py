"""Replay each sign to settlement, then measure the posted reserve comparison."""

from concurrent.futures import ProcessPoolExecutor
import gzip
from hashlib import sha256
import json
from pathlib import Path
import sys

import numpy as np

from ..duet_split import release as launch
from .candidate import Race

TAPES = Path(__file__).with_name("services.gz")
SERVICES = 128
PAIR = [0, 6]


def one(key):
    _, i = key
    delay = launch.TIMES[i // launch.PER_DELAY]
    sim, prefix = launch.settle(key, delay, Race)
    posted = [0] * 30
    for row in prefix:
        if row[0] == "load":
            posted[row[1]] = row[6]["electric"][0]
    assert posted == sim.electric.tolist()
    sim.publish(posted)
    rng = np.random.default_rng([launch.SEED, 5, i])
    edge = sim.mesh.pair.tolist().index(PAIR)
    data = []
    for _ in range(SERVICES):
        for rec, ans in sim.service(edge, rng):
            mask = sum((x["answer"] == "ready") << j for j, x in enumerate(ans))
            data.append(
                [rec["choice"], mask, *rec["before"]["reserve2"], *rec["after"]["reserve2"]]
            )
            if len(data) > 10000:
                raise RuntimeError(f"unfinished trial {i}")
    sim.check()
    sim.budget_check()
    sim.publish(posted)
    return prefix, data


def generate(workers):
    if not __debug__:
        raise RuntimeError("Enable the custody checks")
    with ProcessPoolExecutor(max_workers=workers) as pool:
        trials = list(pool.map(one, launch.other_keys(), chunksize=4))
    prefix, data = zip(*trials, strict=True)
    raw = json.dumps(prefix, separators=(",", ":"), allow_nan=False).encode()
    assert gzip.decompress(launch.OTHER.read_bytes()) == raw
    print("settlement", sha256(raw).hexdigest())
    raw = json.dumps(data, separators=(",", ":"), allow_nan=False).encode()
    if not TAPES.exists():
        with TAPES.open("xb") as f:
            f.write(gzip.compress(raw, compresslevel=6, mtime=0))
    assert gzip.decompress(TAPES.read_bytes()) == raw
    print("services", sha256(raw).hexdigest(), sum(map(len, data)))


if __name__ == "__main__":
    generate(int(sys.argv[1]) if len(sys.argv) > 1 else 3)
