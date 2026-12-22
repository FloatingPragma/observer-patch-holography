"""Complete releases and publication by all twenty homes."""

from concurrent.futures import ProcessPoolExecutor
from copy import deepcopy
import gzip
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
import sys

import numpy as np

from ..duet_cycle.run import duet, face, publish, seal
from .memory import MODES, opening, release

ARCHIVE = Path(__file__).with_name("packets.gz")
SHOTS = 2**20
REPEATS = 4096
PANELS = tuple(product((16, 32), (0, 1, 4)))


def settings(payment, shell):
    for mode in MODES:
        yield mode, 6
        if payment == 32:
            if shell == 0:
                yield mode, 5
            elif mode in ("price", "answer"):
                yield mode, 7


def survey(sim, rng, reports, repeats):
    for i, homes in enumerate(sim.face_homes):
        op = duet.Opportunity("face", i, 0)
        masks = np.array([face(sim, op, rng) for _ in range(repeats)], np.uint8)
        for j, h in enumerate(homes):
            replies = (masks >> j) & 1
            reports[h]["faces"][i] = np.packbits(replies).tobytes().hex()
    seal(sim)
    assert np.max(abs(sim.hands[:, :4])) < 1e-12


def collect(sim, mode, stop, rng, reports, shots):
    prob = release(sim, mode, stop)
    # Fresh preparations on the same axial rays. Run the entire terminal
    # transition once for each possible address, independently of the word.
    credits = []
    for h in range(20):
        end = deepcopy(sim)
        end.deposit(h)
        seal(end)
        assert np.array_equal(end.reserve2 - sim.reserve2, np.eye(20)[h] * sim.flying)
        credits.append(int(end.reserve2[h] - sim.reserve2[h]))
    draws = rng.choice(prob.size, shots, p=prob.ravel()).astype("<u4")
    counts = np.bincount(draws, minlength=prob.size).reshape(prob.shape)
    for h, row in enumerate(counts):
        reports[h]["stops"].append(
            [
                mode,
                stop,
                shots,
                credits[h] * int(row.sum()),
                {int(i): int(row[i]) for i in np.flatnonzero(row)},
            ]
        )
    return sha256(draws.tobytes()).hexdigest()


def panel(setting, repeats=REPEATS, shots=SHOTS):
    payment, shell = setting
    sim = opening(payment, shell)
    reports = [dict(faces={}, stops=[]) for _ in range(20)]
    seed = [20261222, 226, payment, shell]
    survey(sim, np.random.default_rng(seed), reports, repeats)
    digests = []
    for mode, stop in settings(payment, shell):
        rng = np.random.default_rng([*seed, 1 + MODES.index(mode), stop])
        digests.append(collect(sim, mode, stop, rng, reports, shots))
    books = publish([json.dumps(r, separators=(",", ":")).encode() for r in reports])
    return dict(
        preparation=setting,
        digests=digests,
        reports=[json.loads(books[h]) for h in range(20)],
    )


def save(workers, path=ARCHIVE):
    if not __debug__:
        raise RuntimeError("Enable accounting checks")
    with ProcessPoolExecutor(workers) as pool:
        out = json.dumps(list(pool.map(panel, PANELS)), separators=(",", ":")).encode()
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
