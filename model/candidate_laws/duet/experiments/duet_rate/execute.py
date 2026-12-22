"""Execute preparation, native clock questions, signal and all payments at the same prices."""

import gzip
from hashlib import sha256
from pathlib import Path

import numpy as np

from model.candidate_laws.duet import candidate as duet
from model.candidate_laws.duet.openwave.energy_clock import prepare, calibrate
from model.candidate_laws.duet.experiments.duet_paid import meter, release

BASE = Path(__file__).parent
SEED = 2026122133
SHOTS = 1536
SETTINGS = ("AA", "AB", "BA", "BB", "A2", "B2", "four", "strong")


class Rate(duet.ExponentialRepair):
    """Charge the mean of the spare and incident prices at every local comparison."""

    flying = 0

    def total(self):
        return super().total() + self.flying

    def readiness_spec(self):
        return dict(readiness_rule="equal_shares", beta=duet.BETA)

    def incident(self, home):
        return sum(int(self.electric[e]) ** 2 for e in self.links[home])

    def readiness_prices(self, home, store_levels):
        a = int(self.reserve2[home]) - 6
        w = self.incident(home)
        return [(n + (w - a) / 2, m) for n, m in store_levels], dict(
            spare=a, incident=w
        )

    def __init__(self, loads):
        super().__init__(loads, *prepare.graph())
        self.links = [
            np.flatnonzero((self.mesh.pair == h).any(axis=1)) for h in range(20)
        ]
        assert all(len(indices) == 3 for indices in self.links)

    def debit(self):
        assert self.flying == 0 and self.reserve2[5] > 6
        self.reserve2[5] -= 1
        self.flying = 1
        self.check()
        self.budget_check()

    def deposit(self, h):
        assert self.flying == 1
        self.flying = 0
        self.reserve2[h] += 1
        self.check()
        self.budget_check()


def opening(name, rng):
    if name not in SETTINGS:
        raise ValueError("Unknown preparation")
    loads = np.ones(20, int)
    if name in SETTINGS[:4]:
        edge = prepare.EDGES[name[0]]
        loads[edge[0]], loads[edge[1]] = 0, 2
    sim = Rate(loads)
    sim.hands[:] = np.eye(5)[4]
    sim.reserve2.fill(6)
    sim.reserve2[5] += 1
    if name in SETTINGS[:4]:
        # Only the two input rays. The comparison itself runs on Rate.
        sim.hands[:] = calibrate.opening(edge, extra=True)[0].hands
    elif name in ("A2", "B2"):
        sim.reserve2[list(prepare.EDGES[name[0]])] += 2
    else:
        addresses = rng.choice([h for h in range(20) if h != 5], 4, replace=False)
        sim.reserve2[addresses] += 1
        if name == "strong":
            sim.reserve2[addresses[0]] += 15
    sim.energy2 = sim.total()
    start = sim.reserve2.tolist()
    tape = []
    if name in SETTINGS[:4]:
        for op in prepare.word(*name):
            tape.append(release.contact(sim, *op, rng))
        assert tape[0][4][-1][-2:] == [4, 4]
    release.seal(sim)
    assert np.allclose(sim.hands[:, :3], 0, rtol=0, atol=1e-14)
    return sim, dict(start=start, offers=tape, prices=sim.reserve2.tolist())


def survey(sim, rng):
    masks = []
    for index in range(len(sim.face_homes)):
        op = duet.Opportunity("face", index, 0)
        record, answers = sim.compare(op, rng)
        assert (
            record["outcome"] in ("stable", "waiting")
            and record["before"] == record["after"]
        )
        assert len(answers) == 5 and [a["home"] for a in answers] == list(
            sim.face_homes[index]
        )
        masks.append(sum((a["answer"] == "ready") << j for j, a in enumerate(answers)))
    return masks


def flight(sim, split, rng):
    start = sim.reserve2.copy()
    sim.debit()
    answers = survey(sim, rng)
    posts = tuple(int(sim.reserve2[h]) - 6 + sim.incident(h) for h in range(20))
    # Reuse the full 1,536-step vector only for identical input and settings.
    probs = release.arrival(5, posts, split)
    h, slot = divmod(int(rng.choice(100, p=probs)), 5)
    sim.deposit(h)
    path = meter.route(sim, h, 5, rng)
    release.seal(sim)
    assert np.array_equal(start, sim.reserve2)
    return [answers, h, slot, path]


def run(index, shots=SHOTS):
    rng = np.random.default_rng([SEED, index])
    name = SETTINGS[index]
    sim, prep = opening(name, rng)
    groups = []
    for split in (0, 4, 8):
        records = [flight(sim, split, rng) for _ in range(shots)]
        groups.append([split, records])
        print(index, split, len(records), flush=True)
    return [name, prep, groups]


def save():
    if not __debug__:
        raise RuntimeError("Enable accounting checks")
    data = release.encoded([run(i) for i in range(len(SETTINGS))])
    path = BASE / "records.json.gz"
    if path.exists():
        if gzip.decompress(path.read_bytes()) != data:
            raise ValueError("Different survey or capture records")
    else:
        with path.open("xb") as f:
            f.write(gzip.compress(data, mtime=0))
    print(len(data), sha256(data).hexdigest())


if __name__ == "__main__":
    save()
