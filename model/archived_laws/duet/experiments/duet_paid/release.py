"""L0 settlement, exchange of one half through occupied slots, then ordinary Duet work."""

from functools import cache
import gzip
from hashlib import sha256
from itertools import product
import json
from pathlib import Path

import numpy as np

from model.candidate_laws.duet import candidate as law
from model.candidate_laws.duet.openwave.energy_clock import calibrate, prepare
from model.candidate_laws.duet.quantum.instrument import event

BASE = Path(__file__).parent
SEED = 2026122130
REPEATS = 2048
INNER = 16
GROUPS = 96


@cache
def layout():
    mesh, _, _ = prepare.graph()
    edges = mesh.pair.tolist()
    adj = [
        sorted(j for a, b in edges for i, j in [(a, b), (b, a)] if i == h)
        for h in range(20)
    ]
    slots = np.array(
        [[3 * j + adj[j].index(i) for j in row] for i, row in enumerate(adj)]
    )
    assert np.array_equal(slots.ravel()[slots], np.arange(60).reshape(20, 3))
    depth = int(law.sphere._flood(adj)["latest_seal_version"])
    return adj, slots, depth


def seal(sim):
    adj, _, depth = layout()
    assert law.sphere._consent(sim.load, np.array(adj).T, depth) == 0
    assert np.all(sim.load == 1) and max(abs(sim.cycles.T @ sim.electric)) <= 2
    sim.check()
    sim.budget_check()
    # Each bit means the author's entire prefix through this publication.
    bank = [1 << i for i in range(20)]
    for _ in range(depth):
        bank = [
            bank[h] | bank[x] | bank[y] | bank[z] for h, (x, y, z) in enumerate(adj)
        ]
    assert all(mask == (1 << 20) - 1 for mask in bank)


def contact(sim, kind, a, b, rng):
    # On waits neither the prices nor the signed edge changes. Retain all replies.
    op = event(
        sim,
        tuple(sorted((a, b))),
        int(a > b),
        "load" if kind == "strict" else "reserve",
    )
    answers = []
    opening = sim.snapshot(op)
    while True:
        rec, read = sim.compare(op, rng)
        assert rec["before"] == opening
        answers.append([r["answer"] for r in read])
        if rec["outcome"] != "waiting":
            break
        assert rec["after"] == opening
    assert rec["outcome"] == kind

    def compact(row):
        return row["load"] + row["reserve2"] + row["electric"]

    return [kind, a, b, compact(opening), answers, compact(rec["after"])]


def local_slots(posts, split):
    """Common refusal with one attenuation shared by every non-even slot."""

    def vector(q):
        p = np.exp((3 + np.sqrt(5) - q) / 32)
        return np.sqrt([1 - p, p])

    low, high = vector(14 - split), vector(14 + split)
    scale = np.exp(-np.asarray(posts) / 64) / INNER
    hop = scale * np.sqrt(low[1] * high[1] / 3)
    odd = scale * np.linalg.norm(low - high) / 2
    v = np.column_stack([hop, hop, hop, np.sqrt(1 - 3 * hop**2 - odd**2), odd])
    if not np.allclose((v * v).sum(axis=1), 1, atol=5e-16, rtol=0):
        raise ValueError("Invalid local reflection")
    return v


@cache
def arrival(sender, posts, split):
    """Integrate each distinct deterministic input once, through every exchange."""
    _, index, _ = layout()
    v = local_slots(posts, split)
    state = np.zeros_like(v)
    state[sender] = v[sender]
    for _ in range(INNER * GROUPS):
        state = 2 * v * np.sum(v * state, axis=1, keepdims=True) - state
        state[:, :3] = state[:, :3].ravel()[index]
        state[:, 4] *= -1
        if abs(np.vdot(state, state) - 1) > 2e-10:
            raise ValueError("Loss of occupation")
    probs = state.ravel() ** 2
    return tuple(probs / probs.sum())


def emission(sim, sender, split, rng):
    if sim.reserve2[sender] <= 6:
        raise ValueError("No half available")
    start = int(sim.reserve2[sender])
    sim.reserve2[sender] -= 1
    assert sim.total() + 1 == sim.energy2
    sim.budget_check()
    # Each setting uses only its home's current reserve and incident contact reports.
    posts = sim.reserve2.copy() - 6
    for (a, b), e in zip(sim.mesh.pair, sim.electric, strict=True):
        posts[a] += e * e
        posts[b] += e * e
    probs = arrival(sender, tuple(map(int, posts)), split)
    pick = int(rng.choice(len(probs), p=probs))
    h, slot = divmod(pick, 5)
    before = int(sim.reserve2[h])
    sim.reserve2[h] += 1
    sim.check()
    sim.budget_check()
    return [sender, start, split, h, slot, before]


def run(arm, trial):
    i, j = arm
    rng = np.random.default_rng([SEED, ord(i), ord(j), trial])
    sim, _ = calibrate.opening(prepare.EDGES[i], extra=True)
    total = sim.energy2
    assert total == 125
    opening = [contact(sim, *spec, rng) for spec in prepare.word(i, j)]
    seal(sim)
    assert np.allclose(abs(sim.hands[:, 4]), 1, atol=1e-12, rtol=0)
    adj, _, _ = layout()
    waves = []
    for sender in (5, *prepare.EDGES[j]):
        split = 0 if sender == 5 else int(rng.choice([4, 8]))
        notice = emission(sim, sender, split, rng)
        h = notice[3]
        bit = int(rng.integers(2))
        payee = adj[h][-1 if bit else 0]
        payment = contact(sim, "transferred", h, payee, rng)
        seal(sim)
        assert sim.energy2 == total
        waves.append([notice, bit, payment])
    return [arm, trial, opening, waves]


def encoded(records):
    return json.dumps(
        records, ensure_ascii=True, separators=(",", ":"), allow_nan=False
    ).encode()


def campaign():
    if not __debug__:
        raise RuntimeError("Enable accounting checks")
    for a, b in product("AB", repeat=2):
        for trial in range(REPEATS):
            yield run(a + b, trial)
        print(a + b, arrival.cache_info(), flush=True)


def save():
    tape = BASE / "journals.json.gz"
    data = encoded(list(campaign()))
    if tape.exists():
        if gzip.decompress(tape.read_bytes()) != data:
            raise ValueError("Journal replay changed")
    else:
        with tape.open("xb") as f:
            f.write(gzip.compress(data, mtime=0))
    print(len(data), sha256(data).hexdigest())


if __name__ == "__main__":
    save()
