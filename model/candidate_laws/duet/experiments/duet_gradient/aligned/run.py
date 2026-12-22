"""Physical comparisons use the last published price until a new agreement."""

from concurrent.futures import ProcessPoolExecutor
import gzip
from hashlib import sha256
import json
from pathlib import Path
import sys
import numpy as np

from .law import Aligned
from ..run import duet, publish, seal, clicks

ARCHIVE = Path(__file__).with_name("aligned.gz")
SEED = [20261222, 236]
N = 8192
FACE = 4096
# Chosen by a survey of integer sweeps to exercise the false stop.
ORDER = (10, 4, 8, 2, 11, 6, 3, 9, 0, 5, 7, 1)


def experiment(arm):
    rng = np.random.default_rng([*SEED, arm])
    load = np.ones(20, int)
    if arm < 2:
        load[0], load[4] = 2 * arm, 2 - 2 * arm
    sim = Aligned(load)
    sim.hands[:] = np.eye(5)[4]
    sim.reserve2.fill(6)
    sim.reserve2[0] += 11 if arm < 2 else 12
    if arm < 2:
        sim.reserve2[6] += 1
    sim.energy2 = sim.total()
    sim.check()
    sim.budget_check()
    books = [dict(pairs={}, faces=[], requests=[], posted=[]) for _ in range(20)]

    def request(kind, index, bit, expected):
        op = duet.Opportunity(kind, int(index), int(bit))
        actors = sim.actors(op)
        while True:
            rec, ans = sim.compare(op, rng)
            answers = [
                int(a["answer"]) if k >= len(actors) else int(a["answer"] == "ready")
                for k, a in enumerate(ans)
            ]
            for h in actors:
                books[h]["requests"].append(
                    [kind, int(index), int(bit), answers, rec["outcome"]]
                )
            if rec["outcome"] != "waiting":
                if rec["outcome"] != expected:
                    raise ValueError(f"Expected {expected}, got {rec['outcome']}")
                return

    def approve(face):
        request("face", face, 0, "stable")

    def settle():
        operations = sim.clear(approve, ORDER)
        for h, b in enumerate(books):
            b["posted"].append(int(sim.posted[h]))
        return operations

    def read_face():
        op = duet.Opportunity("face", 9, 0)
        data = bytearray()
        for _ in range(FACE):
            rec, ans = sim.compare(op, rng)
            assert rec["outcome"] in ("stable", "waiting")
            data.append(sum((a["answer"] == "ready") << k for k, a in enumerate(ans)))
        for h in sim.actors(op):
            books[h]["faces"].append(data.hex())

    def send(route):
        for a, b in zip(route, route[1:]):
            edge = sim.mesh.pair.tolist().index(sorted((a, b)))
            for _ in range(12):
                request("reserve", edge, a > b, "transferred")

    if arm < 2:
        request("load", 22, 1 - arm, "odd")
    else:
        send([0, 6] if arm == 2 else [0, 1, 5, 15, 6])
    changes = [settle()]
    for i, (a, b) in enumerate(sim.mesh.pair.tolist()):
        if {a, b}.isdisjoint((0, 6)):
            op = duet.Opportunity("reserve", i, 0)
            data = clicks(sim, op, N, rng)
            for h in (a, b):
                books[h]["pairs"][i] = data
    read_face()
    if arm < 2:
        request("load", 22, arm, "odd")
    else:
        send([6, 0])
    changes.append(settle())
    read_face()
    if arm < 2:
        request("load", 4, 0, "strict")
        changes.append(settle())
    seal(sim)
    copies = publish([json.dumps(b, separators=(",", ":")).encode() for b in books])
    return dict(
        arm=arm, changes=changes, books=[json.loads(copies[h]) for h in range(20)]
    )


def save(workers, path=ARCHIVE):
    if not __debug__:
        raise RuntimeError("Enable accounting checks")
    with ProcessPoolExecutor(workers) as pool:
        out = json.dumps(
            list(pool.map(experiment, range(4))), separators=(",", ":")
        ).encode()
    if path.exists():
        if gzip.decompress(path.read_bytes()) != out:
            raise ValueError("Different records")
    else:
        path.parent.mkdir(parents=True, exist_ok=True)
        with path.open("xb") as f:
            f.write(gzip.compress(out, mtime=0))
    print(len(out), sha256(out).hexdigest())


if __name__ == "__main__":
    save(int(sys.argv[1]), *map(Path, sys.argv[2:]))
