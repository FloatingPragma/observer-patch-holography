"""Check the launch, lottery, clock instrument and end of each Duet flight."""

import argparse
import gzip
import json
from concurrent.futures import ProcessPoolExecutor
from hashlib import sha256
from math import log
from pathlib import Path

import numpy as np

from model.candidate_laws.duet import candidate as duet

from . import candidate, flight


def history(directory, run):
    raw = gzip.decompress(
        (directory / run["law"] / f"{run['seed']}.json.gz").read_bytes()
    )
    if sha256(raw).hexdigest() != run["sha256"]:
        raise ValueError("Contact digest mismatch")
    rows = json.loads(raw)
    if len(rows) != run["contacts"]:
        raise ValueError("Incomplete history")
    return rows


def check_run(item):
    """Compute each coin independently, then reuse Duet's action and receiving meters."""
    directory, run = item
    rows = history(directory, run)
    sign = run["sign"]
    shared = run["law"] == candidate.NAME
    law = duet.ExponentialRepair(
        [1 + sign] + [1] * 19, *flight.layout(), readiness=False
    )
    if run["profile"] != "raised":
        law.reserve2[:] = 18
    if run["profile"] == "neighbour":
        law.reserve2[6] += 20
    law.energy2 = law.total()
    law.hands[int(run["hand"] == "mixed") :] = [0, 0, 0, 0, 1]
    carried = visits = 0
    for i, (homes, tick) in enumerate(decisions(law, shared, run["seed"], rows)):
        visits += 13 in homes
        carried += tick
        assert (carried >= 12 and bool(visits)) == (i + 1 == len(rows))
    return len(rows)


def decisions(law, shared, seed, rows):
    scores = np.array([0, 1, 1, duet.GAMMA, duet.GAMMA])
    rng = np.random.default_rng(seed)
    for homes, packet, ready, mask, tags in rows:
        kind = ("load", "face", "reserve")[
            int(np.searchsorted([0.65, 0.90], rng.random()))
        ]
        index = int(rng.integers(12 if kind == "face" else 30))
        choice = int(rng.integers(5 if kind == "face" else 2))
        op = duet.Opportunity(kind, index, choice)
        assert tuple(homes) == law.actors(op)
        assert tuple(packet[k] for k in ("kind", "index", "choice")) == (
            kind,
            index,
            choice,
        )
        before = law.snapshot(op)
        assert before == packet["before"]
        tick = False
        if shared:
            cap = -32 * log(max(rng.random(), np.finfo(float).tiny))
        for h, bit, flag in zip(homes, ready, mask, strict=True):
            n = int(law.reserve2[h]) - 6
            assert flag is (bool(n < cap) if shared else None)
            u = rng.random()
            if flag is False:
                assert not bit
                continue
            b = (3 + (0 if shared else n / 2) - scores) / 16
            p = np.exp(-b)
            hit = np.sum(p * np.abs(law.hands[h]) ** 2)
            assert bit is bool(u < hit)
            if law.load[h] != 1:
                tick = bit
            factor = np.exp((-0.5 + 1j) * b) if bit else np.sqrt(1 - p)
            law.hands[h] *= factor
            law.hands[h] /= np.linalg.norm(law.hands[h])
        if all(ready):
            action, readings = law.compare(op, rng)
            assert action == packet
            assert [[x["home"], x["kind"], x["answer"]] for x in readings] == tags
        else:
            assert (
                not tags
                and packet["outcome"] == "waiting"
                and packet["after"] == before
            )
        yield homes, tick


def manifest(directory):
    data = json.loads((directory / "manifest.json").read_bytes())
    runs = data["runs"]
    assert [
        (r["law"], r["profile"], r["sign"], r["hand"], r["seed"]) for r in runs
    ] == list(flight.designs(data.get("repeat", False)))
    return runs


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable checks")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("--workers", type=int, default=4)
    args = parser.parse_args()
    runs = manifest(args.directory)
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        counts = list(
            pool.map(check_run, ((args.directory, r) for r in runs), chunksize=8)
        )
    print(len(counts), "releases,", sum(counts), "contacts checked")
