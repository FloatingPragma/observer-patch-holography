"""Sample unsteered pairs and keep the local record of the sign released at 0."""

from concurrent.futures import ProcessPoolExecutor
from copy import deepcopy
import gzip
from hashlib import sha256
import json
from pathlib import Path
import sys

import numpy as np

from ... import candidate as law
from ...quantum.instrument import pair_branches
from ..calorimeter.flight import KINDS, OUT, apparatus
from ..frames.survey import opening

SEED = 202612220502
N = 128
REPEATS = 16
ARCHIVE = Path(__file__).with_suffix(".json.gz")


def detector(before, op, slot, coin, rng):
    """All detector branches of this last comparison, with four launch phases."""
    branches, record = pair_branches(before, op)
    assert record["outcome"] == "strict"
    homes = before.actors(op)
    inputs = []
    for k in range(4):
        left, right = rays = before.hands[list(homes)].copy()
        # Equivalent launch on this prefix. The unmeasured sign has
        # undergone block-preserving maps and changes of address only.
        rays[slot, 3:] *= 1j ** (k - coin)
        inputs.append(np.kron(left, right))
    result = np.zeros((4, 3, 5))
    for key, action in branches.items():
        if key[:2] == (0, 0):
            w, tag = key[3 - slot], key[5 - slot]
            result[:, w, tag] += (abs(action @ np.array(inputs).T) ** 2).sum(axis=0)
    success = result.sum(axis=(1, 2))
    assert min(success) > 0 and np.ptp(success) < 2e-12
    result /= success[:, None, None]
    table = result.sum(axis=1)
    draws = [rng.choice(5, REPEATS, p=row).tolist() for row in table]
    return result, draws


def one(n, observe=None):
    t = 2 * (n % 2) - 1
    sim = opening(0, t)
    rng, settings, repeat = [np.random.default_rng([SEED, n, i]) for i in range(3)]
    coin = int(settings.integers(4))
    sim.hands[0] = (np.eye(5)[0] + 1j**coin * np.eye(5)[3]) / np.sqrt(2)
    holder = 0
    rows, turns = [], []
    for _ in range(100000):
        op = law.proposal(rng, sim)
        homes = sim.actors(op)
        if (
            holder is not None
            and op.kind == "load"
            and holder in homes
            and sim.load[homes[0]] + sim.load[homes[1]] == 2
        ):
            snapshot = deepcopy(sim)
        record, answers = sim.compare(op, rng)
        if observe is not None:
            observe(op, homes, record, answers)
        outcome = record["outcome"]
        if holder is not None and holder in homes:
            a, b = record["before"], record["after"]
            i = homes.index(holder)
            assert a["load"][i] == 1 + t
            swap = outcome in ("strict", "odd") and b["load"][i] != 1 + t
            j = 1 - i if swap else i
            rows.append(
                [
                    KINDS.index(op.kind),
                    int(op.index),
                    int(op.choice),
                    int(answers[i]["answer"] == "ready"),
                    OUT.index(outcome),
                    int(swap),
                    a["reserve2"][i],
                    b["reserve2"][j],
                ]
            )
            if swap:
                gain = b["load"][0] - a["load"][0]
                turns.append(a["electric"][0] * gain)
                holder = homes[j]
            if outcome == "strict":
                assert swap and all(sim.load == 1)
                result, draws = detector(snapshot, op, i, coin, repeat)
                work, phase = answers[2 + j], answers[4 + j]
                assert work["home"] == phase["home"] == holder
                w = law.LEVELS.index(work["answer"])
                np.testing.assert_allclose(
                    result[coin].sum(axis=1), work["probabilities"], atol=2e-12, rtol=0
                )
                np.testing.assert_allclose(
                    result[coin, w] / result[coin, w].sum(),
                    phase["probabilities"],
                    atol=2e-12,
                    rtol=0,
                )
                report = [w, int(phase["answer"])]
                holder = None
        if holder is None and max(abs(sim.cycles.T @ sim.electric)) <= 2:
            break
    else:
        raise ValueError(f"Incomplete launch {n}")
    sim.check()
    sim.budget_check()
    _, adj, bound = apparatus()
    assert law.sphere._consent(sim.load, np.array(adj).T, bound) == 0
    # Previous-version union of reports after settlement.
    bank = [1 << i for i in range(20)]
    for _ in range(bound):
        bank = [
            bank[i] | bank[x] | bank[y] | bank[z] for i, (x, y, z) in enumerate(adj)
        ]
    assert all(q == 2**20 - 1 for q in bank)
    return [t, coin, rows, report, turns, result.round(13).tolist(), draws]


def generate():
    with ProcessPoolExecutor(max_workers=2) as pool:
        data = list(pool.map(one, range(N)))
    return json.dumps(data, separators=(",", ":")).encode()


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    raw = generate()
    if sys.argv[1:] == ["--write"] and not ARCHIVE.exists():
        ARCHIVE.write_bytes(gzip.compress(raw, mtime=0))
    assert gzip.decompress(ARCHIVE.read_bytes()) == raw
    print(sha256(raw).hexdigest())
