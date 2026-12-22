"""Independent check of both the strict split and the ordinary comparisons."""

import argparse
from concurrent.futures import ProcessPoolExecutor
from functools import lru_cache, partial
import json
from math import exp, pi, sqrt
from pathlib import Path

import numpy as np

from model.candidate_laws.duet import candidate as duet

from . import candidate, echo, face_read, face_trial as trial, flight


@lru_cache(maxsize=1)
def addresses():
    mesh = flight.layout()[0]
    pairs = mesh.pair.tolist()
    faces = {
        int(c): sorted(set(mesh.pair[idx].flatten().tolist()))
        for corners, indices, _ in mesh.rings
        for c, idx in zip(corners, indices, strict=True)
    }
    return pairs, faces


def launch(r, prob):
    # Rebuild the proposal classes from the law's contacts, independently
    # of the published neighbours used to generate the schedule.
    edges, _ = addresses()
    choose = np.random.default_rng([r["seed"], 0])
    count = 1 if r["arm"] == "spokes" else (0 if choose.random() < prob else 2)
    options = sorted(
        pair for pair in edges if sum(h in trial.RING for h in pair) == count
    )
    edge = options[choose.integers(10)]
    prep = r["preparation"]
    assert prep["edge"] == edge and prep["flip"] == choose.integers(2)
    shared = r["law"] == candidate.NAME
    stream = np.random.default_rng([r["seed"], 1])
    p = exp((sqrt(5) - 3) / 32)
    assert prep["attempts"]
    for k, (action, answers) in enumerate(prep["attempts"]):
        if shared:
            stream.random()
        marks = ["ready" if stream.random() < p else "wait" for _ in edge]
        assert answers[:2] == marks
        if "wait" in marks:
            assert (
                action == "waiting"
                and len(answers) == 2
                and k + 1 < len(prep["attempts"])
            )
            continue
        assert k + 1 == len(prep["attempts"]) and action == "strict"
        # Both inputs occupy the upper block. The work meter there has
        # weights 2/15, 2/15 and 11/15. Upon exchange, the first analyser
        # sees the conjugate turn and the second sees the forward turn.
        work = [
            (0, 1, 3)[int(t >= 2 / 15) + int(t >= 4 / 15)] for t in stream.random(2)
        ]
        port = int(flight.layout()[0].port[edges.index(edge)])
        turn = duet.pulse(port, -pi / 6)
        phase = [
            3 + int(stream.random() >= abs(v[3]) ** 2)
            for v in (turn.conj().T[:, 4], turn[:, 4])
        ]
        assert answers[2:] == work + phase
    return set(edge)


def check_free(r, holders, rows):
    """Rebuild the ordinary post-launch reports given the two holders."""
    pairs, faces = addresses()
    holders = set(holders)
    assert len(holders) == 2
    stream = np.random.default_rng([r["seed"], 2])
    shared = r["law"] == candidate.NAME
    p = exp((sqrt(5) - 3) / 32)
    z = exp(-1 / 32)
    for k, row in enumerate(rows):
        kind, index, choice, homes, bits, mask, before, after, action = row
        u = stream.random()
        assert kind == ("load" if u < 0.65 else ("face" if u < 0.90 else "reserve"))
        addrs = faces if kind == "face" else pairs
        assert index == stream.integers(len(addrs))
        assert homes == addrs[index] and choice == stream.integers(len(homes))
        assert before == [6 + int(h in holders) for h in homes]
        admitted = stream.random() if shared else None
        for h, b, m in zip(homes, bits, mask, strict=True):
            threshold = z if h in holders else 1.0
            assert m is (bool(admitted < threshold) if shared else None)
            assert b is bool(
                stream.random() < p * (1 if shared else threshold) and m is not False
            )
        done = False
        if not all(bits):
            assert action == "waiting"
        elif kind == "reserve" and homes[choice] in holders:
            assert action == "transferred"
            holders.remove(homes[choice])
            target = homes[1 - choice]
            done = target in holders
            holders.add(target)
        else:
            assert (
                action
                == dict(load="quiet", face="stable", reserve="empty_reserve")[kind]
            )
        assert done == (k + 1 == len(rows))
        assert after == [6 + (1 + int(done)) * int(h in holders) for h in homes]
    assert len(holders) == 1
    return holders.pop()


def verify(folder, caps, r):
    holders = launch(r, caps[r["law"]])
    rows = echo.packet(folder, r)
    check_free(r, holders, rows)
    # Check delivered summaries against the raw local views in the archive.
    if folder.name == "ring":
        ring = face_read.ring_read(face_read.deliver(rows, trial.RING))
        assert ring["closed"] == int(set(rows[-1][3]) <= trial.RING)
        both = [
            r
            for r in rows
            if r[0] == "load" and set(r[3]) <= trial.RING and r[6] == [7, 7]
        ]
        assert (len(both), sum(r[4] == [False, False] for r in both)) == (
            ring["occupied"],
            ring["both"],
        )
    else:
        for sites in (trial.FRONT, trial.BACK):
            seen = face_read.face_read(face_read.deliver(rows, sites), sites)
            assert seen["closed"] == int(set(rows[-1][3]) <= sites)
            internal = [r for r in rows if r[0] == "face" and set(r[3]) == sites]
            assert len(internal) == seen["views"]
            # Both faces have a cyclic numbering, independently of contact lookup.
            assert seen["inside"] == sum(
                abs(i - j) in (2, 3)
                for row in internal
                if row[6].count(7) == 2
                for i, j in [[h for h, t in zip(row[3], row[6], strict=True) if t == 7]]
            )
    return len(rows), len(r["preparation"]["attempts"])


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable checks")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path)
    folder = parser.parse_args().folder
    inputs = json.loads((folder / "inputs.json").read_bytes())
    for name, p in inputs["caps"].items():
        assert abs(trial.schedule(name)[0] - p) < 1e-12
    assert inputs["pins"] == trial.pins()
    with ProcessPoolExecutor(max_workers=4) as pool:
        totals = list(
            pool.map(
                partial(verify, folder, inputs["caps"]),
                face_read.runs(folder),
                chunksize=4,
            )
        )
    print(
        len(totals),
        "releases,",
        sum(a for a, b in totals),
        "free and",
        sum(b for a, b in totals),
        "booked comparisons",
    )
