"""One observer compares two independently replayable words."""

import argparse
import json
from hashlib import sha256
from pathlib import Path

import numpy as np

from ..transpose import contact as c

HERE = Path(__file__).parent
N = 2**34
SEED = 202612171612


def middle():
    p = c.path
    x = p.move(0, 1) * 2 + p.move(2, 3) * 2
    z = p.phase(1) * 2 + p.phase(3) * 2
    family = ((), x, z, x + z)
    matrices = []
    for w in family:
        M = c.phase.raw(w) @ p.BASIS
        u = p.BASIS.T.conj() @ M
        c.CHECK(M, p.BASIS @ u)
        a = u[:2, :2]
        c.CHECK(u, np.kron(np.eye(2), a))
        matrices.append(a)
    vec = np.reshape(matrices, (4, 4))
    c.CHECK(vec @ vec.conj().T, 2 * np.eye(4))
    return [c.phase.raw(w + c.MIDDLE) for w in family]


def timing(rng):
    # D: write one tick per record high among the fair failures.
    # First, literal services. Then independent large groups of no-tick
    # events (first trial succeeds). A service resets the record high.
    x = rng.geometric(0.5, 2**18) - 1
    high = np.zeros(len(x))
    ticks = np.zeros(len(x), int)
    for i in range(int(x.max())):
        idx = np.flatnonzero(x > i)
        marks = rng.random(len(idx))
        ticks[idx] += marks > high[idx]
        high[idx] = np.maximum(marks, high[idx])
    counts = []
    for m in (1, 2):
        # Both services are tried. Store ordered success histograms.
        bins = np.full(1, N, dtype=np.int64)
        for _ in range(m):
            hits = rng.binomial(bins, 0.5)
            bins = np.stack([hits, bins - hits], axis=1).ravel()
        counts.append(bins.tolist())
    return {"literal": np.bincount(ticks).tolist(), "services": counts}


def run():
    registration, _ = c.setup()
    old = (c.HERE / "counts.json").read_bytes()
    source = json.loads(old)
    assert registration["manifest"] == source["registration"]["manifest"]
    words = [c.phase.word(row["codes"]) for row in source["rows"]]
    at = [c.phase.raw(w) @ c.path.prepare(0) for w in words]
    reverse = [c.phase.raw(w[::-1]) for w in words]
    xz = middle()
    rng = np.random.default_rng(SEED)

    def counts(probs):
        setup = rng.binomial(N, registration["probability"])
        n = rng.binomial(setup, 0.5)
        bins = rng.multinomial(n, np.full(len(probs), 1 / len(probs)))
        hits = rng.binomial(bins, np.round(probs, 11))
        return [N - setup, setup - n, bins.tolist(), hits.tolist()]

    pairs = []
    for i, u in enumerate(reverse):
        for j, state in enumerate(at):
            if j < i:
                continue
            probabilities = [float(abs((u @ a @ state)[0]) ** 2) for a in xz]
            pairs.append(
                {
                    "i": i,
                    "j": j,
                    "all": counts(probabilities),
                    "fixed": counts(probabilities[:1]),
                }
            )
    return {
        "manifest": registration["manifest"],
        "transpose": sha256(old).hexdigest(),
        "seed": SEED,
        "launches": N,
        "clock": timing(rng),
        "pairs": pairs,
    }


if __name__ == "__main__":
    opt = argparse.ArgumentParser()
    opt.add_argument("--write", action="store_true")
    record = run()
    p = HERE / "receipt.json"
    if opt.parse_args().write:
        p.write_text(json.dumps(record, indent=1) + "\n")
    else:
        assert json.loads(p.read_text()) == record
    print(record["transpose"], record["clock"])
