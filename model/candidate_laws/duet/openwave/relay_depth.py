"""Count returns at 18 before payment. An unknown one-stage rate is the control."""

import gzip
from hashlib import sha256
from itertools import product
import json
from math import exp, pi, prod, sqrt
from pathlib import Path
import sys

import numpy as np

from .. import candidate as law
from ..receipts import same
from .loop import move

RECEIPT = Path(__file__).with_suffix(".json")
RAW = RECEIPT.with_suffix(".json.gz")
SEED = 202612212328
N = 512
ROUTES = ((0, 4, 3, 2, 9), (5, 1), (13, 14, 19))
PAY = {0: 0, 1: 5, 8: 18}


def prepare(graph):
    load = np.ones(20, int)
    for path in ROUTES:
        load[path[0]] = 2
        load[path[-1]] = 0
    sim = law.ExponentialRepair(load, *graph)
    sim.reserve2.fill(12)
    for path in ROUTES:
        sim.reserve2[path[0]] = 12 + len(path) - 3
        sim.reserve2[list(path[1:-1])] = 13
        sim.reserve2[path[-1]] = 11
    sim.hands[:] = np.eye(5)[4]
    sim.energy2 = sim.total()
    sim.check()
    return sim


def run(graph, mode, seed, neighbors, bound):
    sim = prepare(graph)
    rng, lottery = [np.random.default_rng(child) for child in seed.spawn(2)]
    rows = []
    versions = [0] * 20
    ticks = [0] * 20
    bank = [set() for _ in range(20)]
    faces = {k: law.Opportunity("face", k, sim.face_homes[k].index(i)) for k, i in PAY.items()}

    def ask(op):
        homes = list(sim.actors(op))
        row, answers = sim.compare(op, rng)
        for i, q in zip(homes, answers[: len(homes)], strict=True):
            assert q["kind"] == "readiness" and q["home"] == i
            versions[i] += 1
            ticks[i] += int(q["answer"] == "ready")
            bank[i].add(len(rows))
        before = row["before"]["reserve2"]
        after = row["after"]["reserve2"]
        rows.append(
            [
                row["kind"],
                row["index"],
                row["choice"],
                homes,
                [versions[i] for i in homes],
                [ticks[i] for i in homes],
                [r["answer"] for r in answers],
                row["outcome"],
                [a - b for a, b in zip(after, before, strict=True)],
            ]
        )
        return row["outcome"]

    def finish(op):
        while (outcome := ask(op)) == "waiting":
            pass
        return outcome

    for path in ROUTES:
        for a, b in zip(path, path[1:]):
            assert finish(move(sim, a, b, 1)) == ("strict" if b == path[-1] else "odd")
    assert np.all(sim.load == 1) and np.all(sim.reserve2 == 12)
    assert list((sim.electric @ sim.cycles)[[0, 1, 8]]) == [3, -2, -2]
    if mode == "one":
        assert finish(faces[0]) == "released"
    assert finish(faces[8]) == "stable"
    weights = (0, 1, 8) if mode == "two" else (1, 8, 8)
    released = []
    while True:
        k = int(lottery.choice(weights))
        outcome = ask(faces[k])
        if outcome == "released":
            released.append(k)
            if k == 8:
                break
        else:
            assert outcome in {"waiting", "stable"}
    assert released == ([0, 1, 8] if mode == "two" else [1, 8])
    assert np.all(abs(sim.electric @ sim.cycles) <= 2)
    assert all(sim.reserve2[i] == 12 + 2 * int(i in PAY.values()) for i in range(20))
    sim.check()
    sim.budget_check()
    assert law.sphere._consent(sim.load, np.array(neighbors).T, bound) == 0
    for _ in range(bound):
        bank = [s.union(*(bank[j] for j in neighbors[i])) for i, s in enumerate(bank)]
    assert all(len(s) == len(rows) for s in bank)
    return rows


def generate():
    graph = law.graph()
    edges = graph[0].pair.tolist()
    adj = [sorted(v for e in edges if i in e for v in e if v != i) for i in range(20)]
    bound = int(law.sphere._flood(adj)["latest_seal_version"])
    seeds = np.random.SeedSequence(SEED).spawn(2 * N)
    trials = {
        mode: [run(graph, mode, seed, adj, bound) for seed in group]
        for mode, group in zip(("two", "one"), (seeds[:N], seeds[N:]), strict=True)
    }
    return json.dumps(trials, separators=(",", ":"), default=lambda x: x.item()).encode()


def listen(rows):
    # The receiver can sort its own answers without knowing any external order.
    word = []
    for kind, face, _, homes, versions, ticks, answers, outcome, amounts in rows:
        if 18 in homes:
            i = homes.index(18)
            assert kind == "face" and face == 8
            word.append((versions[i], ticks[i], answers[i], outcome, amounts[i]))
    stable = tick = origin = 0
    for n, (version, t, answer, outcome, amount) in enumerate(sorted(word), 1):
        tick += int(answer == "ready")
        assert version == n and tick == t
        if outcome == "released":
            assert amount == 2 and n == len(word) and answer == "ready"
            assert stable >= 1
            return stable - 1, tick - origin
        assert amount == 0 and outcome in ("waiting", "stable")
        if outcome == "stable":
            if stable == 0:
                origin = tick
            stable += 1
    raise AssertionError("no receipt")


def score(trials):
    assert len(trials) == N
    s, t = map(np.array, zip(*(listen(rows[::-1]) for rows in trials)))
    first = (s >= 1).astype(int)
    second = (s >= 2).astype(int)
    a, b = int(first.sum()), int(second.sum())
    d = (a * (a - 1) / (N - 1) - b) / N
    leave = ((a - first) * (a - first - 1) / (N - 2) - (b - second)) / (N - 1)
    w = 1.5 * first - second
    return dict(
        histogram=np.bincount(s).tolist(),
        ticks=int(t.sum()),
        stable=int(s.sum()),
        zero=N - a,
        one=a - b,
        many=b,
        shape=d,
        jackknife=float(leave.std() * sqrt(N - 1)),
        score=float(w.mean()),
        e_value=float(np.prod(1 + 0.2 * (w - 9 / 16))),
        offers=sum(map(len, trials)),
        waits=sum(r[-2] == "waiting" for rows in trials for r in rows),
    )


def prediction():
    """Integrate the face comparison over the unobserved load outcomes."""
    sim = prepare(law.graph())
    hand = sim.hands.copy()
    writers = []
    for path in ROUTES:
        for a, b in zip(path, path[1:]):
            op = move(sim, a, b, 1)
            left, right = sim.actors(op)
            turn = law.pulse(int(sim.mesh.port[op.index]), (2 * op.choice - 1) * pi / 6)
            # All input hands on this comparison are upper, all links blank.
            # Each output at a vacated home is analysed and then left alone.
            hand[right], hand[left] = turn @ hand[left], turn.conj().T @ hand[right]
            writers.append(a)
        writers.append(path[-1])
    assert np.max(abs(hand[:, :3])) < 1e-12
    low = abs(hand[writers, 3]) ** 2 / 2
    result = {m: np.zeros(5) for m in ("two", "one")}
    for bits in product((0, 1), repeat=len(writers)):
        weight = prod(p if bit else 1 - p for p, bit in zip(low, bits, strict=True))
        rate = np.full(20, exp((law.GAMMA - 6) / 16))
        rate[writers] *= np.exp(-law.GAMMA * np.array(bits) / 16)
        a, b, c = (prod(rate[i] for i in sim.face_homes[k]) for k in (0, 1, 8))
        for m, stages in (("two", (a, b)), ("one", (b / 2,))):
            q = [c / (c + s) for s in stages]
            zero = prod(1 - x for x in q)
            one = zero * sum(q)
            stable = sum(c / s for s in stages)
            ticks = (1 + stable) * rate[18] / c
            result[m] += weight * np.array([zero, one, 1 - zero - one, stable, ticks])
    return {
        m: dict(zip(("zero", "one", "many", "stable", "ticks"), v.tolist(), strict=True))
        for m, v in result.items()
    }


def verify(replay=False):
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    raw = gzip.decompress(RAW.read_bytes())
    if replay:
        assert generate() == raw
    trials = json.loads(raw)
    # Worst mismatch of five vs five and three vs three unshared scores.
    assert exp(5 * law.GAMMA / 16) < 7 / 3 and exp(3 * law.GAMMA / 16) < 63 / 37
    assert set(trials) == {"two", "one"}
    result = dict(
        seed=SEED,
        per_arm=N,
        sha256=sha256(raw).hexdigest(),
        prediction=prediction(),
        arms={k: score(v) for k, v in trials.items()},
    )
    if not same(result, json.loads(RECEIPT.read_text())):
        raise ValueError("Reception record changed")
    return result


if __name__ == "__main__":
    print(json.dumps(verify("--replay" in sys.argv), indent=2))
