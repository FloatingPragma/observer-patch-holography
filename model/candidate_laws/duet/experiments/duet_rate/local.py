"""Spend the same half on repeated launches, with an ordinary payment on every crossing."""

from base64 import b64encode
import gzip
from hashlib import sha256
from pathlib import Path

import numpy as np

from . import execute
from model.candidate_laws.duet.experiments.duet_paid import meter, release

BASE = Path(__file__).parent
SEED = 2026122134
SHOTS = 2**20
PLACES = (("AA", 5), ("AB", 0), ("AA", 0), ("strong", None))


def transition(sim, home, split):
    """Apply the full local reflection and the contact exchange at the debited prices."""
    _, idx, _ = release.layout()
    posts = np.array([int(sim.reserve2[h]) - 6 + sim.incident(h) for h in range(20)])
    posts[home] -= 1
    v = release.local_slots(posts, split)
    initial = np.zeros_like(v)
    initial[home] = v[home]
    signal = 2 * v * np.sum(v * initial, axis=1, keepdims=True) - initial
    signal[:, :3] = signal[:, :3].ravel()[idx]
    signal[:, 4] *= -1
    weights = signal.ravel() ** 2
    assert min(posts) >= 0 and abs(weights.sum() - 1) < 2e-14
    return weights / weights.sum()


def series(sim, home, split, rng, count):
    original = sim.reserve2.copy()
    start = int(original[home])
    assert start > 6 and sim.flying == 0
    # Draw once per trial in a stream separate from all gate decisions.
    # An idle return restores the very same register. Every departure is paid back
    # before the following launch. Reserve payments preserve the upper hand sector.
    shots, gate = rng
    detections = (
        shots.choice(100, size=count, p=transition(sim, home, split))
        .astype("u1")
        .tobytes()
    )
    returns = []
    for result in detections:
        assert sim.flying == 0 and sim.reserve2[home] == start
        sim.reserve2[home] -= 1
        sim.flying = 1
        target = result // 5
        assert sim.reserve2[home] + sim.flying == start
        sim.flying = 0
        sim.reserve2[target] += 1
        if target != home:
            assert result % 5 < 3
            row = release.contact(sim, "transferred", target, home, gate)
            returns.append(row)
            assert np.array_equal(sim.reserve2, original)
        else:
            assert result % 5 >= 3
        assert sim.reserve2[home] == start
    release.seal(sim)
    return [split, b64encode(detections).decode("ascii"), returns]


def run(index, count=SHOTS):
    name, home = PLACES[index]
    sim, prep = execute.opening(
        name, np.random.default_rng([execute.SEED, execute.SETTINGS.index(name)])
    )
    if home is None:
        home = int(sim.reserve2.argmax())
        assert sim.reserve2[home] == 22
    rng = np.random.default_rng([SEED, index, 1])
    before = meter.route(sim, 5, home, rng)
    release.seal(sim)
    prices = sim.reserve2.tolist()
    groups = []
    for split in (0, 4, 8):
        shots = np.random.default_rng([SEED, index, 2, split])
        row = series(sim, home, split, (shots, rng), count)
        groups.append(row)
        print(index, home, split, len(row[2]), flush=True)
    after = meter.route(sim, home, 5, rng)
    release.seal(sim)
    assert sim.reserve2.tolist() == prep["prices"]
    return [name, home, prep, before, prices, groups, after]


def save():
    if not __debug__:
        raise RuntimeError("Enable accounting checks")
    data = release.encoded([run(i) for i in range(len(PLACES))])
    path = BASE / "local.json.gz"
    if path.exists():
        if gzip.decompress(path.read_bytes()) != data:
            raise ValueError("Different local records")
    else:
        with path.open("xb") as f:
            f.write(gzip.compress(data, mtime=0))
    print(len(data), sha256(data).hexdigest())


if __name__ == "__main__":
    save()
