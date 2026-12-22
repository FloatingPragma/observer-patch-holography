"""Calibrate with two separate homes, then predict the first 0 to 6 transfer."""

import argparse
import gzip
import json
from concurrent.futures import ProcessPoolExecutor
from hashlib import sha256
from math import exp, sqrt
from pathlib import Path

import numpy as np

from model.candidate_laws.duet import candidate as duet

from . import flight

# Two preparations at 6 with identical ready probabilities.
UPPER_WEIGHT = (exp(2.5 / 16) - 1) / (exp(duet.GAMMA / 16) - 1)
BLOCK = 256
REPEATS = 64


def preparation(name, high, sign):
    law = flight.prepare(name, "ordinary", sign, "upper")
    law.reserve2[[1, 15]] = 20
    law.reserve2[6] = 12 if high else 7
    law.hands[6] = [1, 0, 0, 0, 0]
    if high:
        law.hands[6] = [sqrt(1 - UPPER_WEIGHT), 0, 0, 0, sqrt(UPPER_WEIGHT)]
    law.energy2 = law.total()
    law.check()
    return law


def experiment(name, high, seed):
    rng = np.random.default_rng(seed)
    sim = preparation(name, high, 1 if seed % 2 else -1)
    events = []
    for _ in range(500):
        op = duet.proposal(rng, sim)
        row, answers = sim.compare(op, rng)
        homes = list(sim.actors(op))
        observed = [
            [a["home"], a["kind"], a["answer"], a.get("admitted")] for a in answers
        ]
        events.append([homes, row, observed])
        if 0 in homes or 6 in homes:
            return events
    raise RuntimeError(f"No contact in {seed}")


def observation(events):
    # Both local first questions must match by address and by contact.
    # No measured answers outside the selected pair enter the calibration.
    homes, row, answers = events[-1]
    near = set(homes) & {0, 6}
    ready = {h: int(a == "ready") for h, k, a, _ in answers if k == "readiness"}
    if len(near) == 2:
        if row["kind"] != "load":
            return "other", 0, 0
        # The intended ballot depends only on the prepared sign.
        if row["choice"] != int(row["before"]["load"][0] == 0):
            return "other", 0, 0
        return "motion", ready[0], int(row["after"]["load"][0] == 1)
    h, ref = (0, 1) if 0 in near else (6, 15)
    if ref not in homes or any(ref in prior for prior, *_ in events[:-1]):
        return "other", 0, 0
    return str(h), ready[h], ready[ref]


def batches():
    start = 260151000
    for name in flight.LAWS:
        for high in (False, True):
            for _ in range(REPEATS):
                yield name, high, start
                start += BLOCK


def run_batch(task):
    directory, (name, high, start) = task
    rows = [experiment(name, high, s) for s in range(start, start + BLOCK)]
    raw = flight.encode(rows)
    with (directory / name / f"{start}.json.gz").open("xb") as f:
        f.write(gzip.compress(raw, compresslevel=3, mtime=0))
    return dict(
        law=name,
        high=high,
        start=start,
        sha256=sha256(raw).hexdigest(),
        contacts=sum(map(len, rows)),
    )


def run(directory, workers):
    directory.mkdir()
    for name in flight.LAWS:
        (directory / name).mkdir()
    pins = {
        f.parent.name + "/" + f.name: sha256(f.read_bytes()).hexdigest()
        for f in map(
            Path, (__file__, flight.__file__, duet.__file__, flight.candidate.__file__)
        )
    }
    with ProcessPoolExecutor(max_workers=workers) as pool:
        out = list(pool.map(run_batch, ((directory, b) for b in batches())))
    (directory / "manifest.json").write_bytes(
        flight.encode(dict(numpy=np.__version__, pins=pins, batches=out))
    )
    print(len(out) * BLOCK, "releases,", sum(x["contacts"] for x in out), "contacts")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable checks")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("--workers", type=int, default=4)
    args = parser.parse_args()
    run(args.directory, args.workers)
