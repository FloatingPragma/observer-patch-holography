"""Exchange one half, route by a comparison outcome and close the balance."""

from functools import cache
import gzip
from hashlib import sha256
from itertools import product
from math import pi

import numpy as np

from . import release
from model.candidate_laws.duet import candidate as law
from model.candidate_laws.duet.openwave.energy_clock import prepare

SEED = 2026122131
SHOTS = 4096
MAX = 256
DELAYS = sorted({n for j in range(1, 10) for n in (2**j - 1, 2**j)})


def matching(adj, left=frozenset(range(20))):
    if not left:
        return []
    i = min(left)
    for j in adj[i]:
        if j in left:
            tail = matching(adj, left - {i, j})
            if tail is not None:
                return [(i, j), *tail]
    return None


def opening(d):
    rng = np.random.default_rng([SEED, d])
    pairs = matching(release.layout()[0]) if d else []
    loads = np.ones(20, int)
    for i, j in pairs:
        loads[i], loads[j] = 0, 2
    sim = law.ExponentialRepair(loads, *prepare.graph())
    sim.reserve2.fill(6 + (14 if d == 16 else 0))
    sim.reserve2[5] += 1
    sim.energy2 = sim.total()
    sim.hands[:] = np.eye(5)[4]
    # The same two calibrated upper hands as the native one-pair preparation.
    tape = []
    fee = np.zeros(20, int)
    for i, j in pairs:
        edge = sim.mesh.pair.tolist().index([i, j])
        turn = law.pulse(int(sim.mesh.port[edge]), -pi / 6)[3:, 3:]
        sim.hands[i, 3:] = turn.conj().T[:, 1]
        sim.hands[j, 3:] = turn[:, 1]
    sim.hands /= np.linalg.norm(sim.hands, axis=1)[:, None]
    for i, j in pairs:
        row = release.contact(sim, "strict", i, j, rng)
        assert row[4][-1][-2:] == [4, 4] and row[-1][-1] == 1
        tape.append(row)
        fee[[i, j]] += 1
    if pairs:
        # The strict exchange carried the launcher's extra half to its partner.
        (partner,) = [i + j - 5 for i, j in pairs if 5 in (i, j)]
        tape.append(release.contact(sim, "transferred", partner, 5, rng))
    release.seal(sim)
    q = sim.reserve2.copy()
    posts = q - 6 + fee
    posts[5] -= 1
    assert np.all(posts == d)
    return sim, posts, dict(offers=tape, prices=q.tolist())


@cache
def distances(home):
    adj = release.layout()[0]
    dist = {home: 0}
    queue = [home]
    for h in queue:
        for i in adj[h]:
            if i not in dist:
                dist[i] = dist[h] + 1
                queue.append(i)
    assert len(dist) == 20
    return dist


def spatial(mode):
    adj = release.layout()[0]
    if mode == 0:
        target = np.ones(20) / np.sqrt(20)
    else:
        a = np.zeros((20, 20))
        a[np.arange(20)[:, None], adj] = 1 / 3
        eig, v = np.linalg.eigh(a)
        band = v[:, np.isclose(eig, eig[-2], rtol=0, atol=1e-12)]
        target = band @ band[5]
        target /= np.linalg.norm(target)
    # Split the occupation by contact rotations. Each fresh child slot is empty.
    dist = distances(5)
    order = sorted(range(20), key=lambda j: (dist[j], j))
    children = [[] for _ in range(20)]
    for x in order[1:]:
        parent = min(i for i in adj[x] if dist[i] == dist[x] - 1)
        children[parent].append(x)
    weight = target**2
    for x in reversed(order):
        weight[x] += sum(weight[i] for i in children[x])
    values = np.zeros(20)
    values[5] = 1
    for x in order:
        rest = weight[x]
        for j in children[x]:
            remaining = target[x] ** 2 + sum(weight[i] for i in children[x] if i > j)
            norm = np.sqrt(weight[j] + remaining)
            if norm:
                values[j] = values[x] * np.sqrt(weight[j]) / norm
                values[x] *= np.sqrt(remaining) / norm
            rest -= weight[j]
        assert abs(rest - target[x] ** 2) < 1e-14
        if target[x] < 0:
            values[x] *= -1
    np.testing.assert_allclose(values, target, atol=2e-14, rtol=0)
    return values


def signals(posts, split, mode):
    _, index, _ = release.layout()
    v = release.local_slots(posts, split)
    initial = v * spatial(mode)[:, None]
    state = initial.copy()
    opportunities = {}
    clock = []
    for group in range(1, max(DELAYS) + 1):
        for _ in range(16):
            state = 2 * v * np.sum(v * state, axis=1, keepdims=True) - state
            state[:, :3] = state[:, :3].ravel()[index]
            state[:, 4] *= -1
            if abs(np.vdot(state, state) - 1) > 2e-10:
                raise ValueError("Invalid occupation")
        if group <= MAX:
            # At launch the sign is positive. Retain the returned sign and home.
            plus = v * np.sum(v * state, axis=1, keepdims=True)
            probs = np.concatenate(
                [np.sum(part**2, axis=1) for part in (plus, state - plus)]
            )
            assert abs(sum(probs) - 1) < 2e-10
            opportunities[group] = probs / probs.sum()
        if group in DELAYS:
            clock.append(float(np.sum((state + initial) ** 2) / 4))
    return opportunities, clock


def route(sim, current, receiver, rng):
    d = distances(receiver)
    adj = release.layout()[0]
    records = []
    while current != receiver:
        other = min(x for x in adj[current] if d[x] < d[current])
        records.append(release.contact(sim, "transferred", current, other, rng))
        current = other
    return records


def ticket(rng):
    order = rng.permutation(2 * MAX + 1)
    hits = np.flatnonzero(order[1:] < order[0])
    return int(hits[0] // 2) + 1 if len(hits) else 0


def cycle(sim, probs, rng, n=None):
    if n is None:
        n = ticket(rng)
    start = sim.reserve2.copy()
    assert start[5] > 6
    sim.reserve2[5] -= 1
    assert sim.total() + 1 == sim.energy2
    sim.budget_check()
    if n:
        odd, site = divmod(int(rng.choice(40, p=probs[n])), 20)
    else:
        odd, site = 0, 5
    sim.reserve2[site] += 1
    sim.check()
    payments = route(sim, site, 19 if odd else 5, rng)
    reading = [int(sim.reserve2[h] - start[h]) for h in (5, 19)]
    assert reading == [-odd, odd]
    repayment = release.contact(sim, "transferred", 19, 5, rng) if reading[1] else None
    assert np.array_equal(start, sim.reserve2)
    release.seal(sim)
    return [n, odd, site, payments, reading, repayment]


def campaign():
    if not __debug__:
        raise RuntimeError("Enable custody checks")
    for d in (0, 2, 16):
        sim, posts, prep = opening(d)
        for split, mode in product((0, 4, 8), (0, 1)):
            probs, clock = signals(posts, split, mode)
            rng = np.random.default_rng([SEED, d, split, mode, 1])
            counts = [int(sum(rng.random(65536) < p)) for p in clock]
            rng = np.random.default_rng([SEED, d, split, mode, 2])
            records = [cycle(sim, probs, rng) for _ in range(SHOTS)]
            yield [d, split, mode, prep, counts, records]
            print(d, split, mode, flush=True)


def save():
    data = release.encoded(list(campaign()))
    path = release.BASE / "meter.json.gz"
    if path.exists():
        if gzip.decompress(path.read_bytes()) != data:
            raise ValueError("Different meter readings")
    else:
        with path.open("xb") as f:
            f.write(gzip.compress(data, mtime=0))
    print(len(data), sha256(data).hexdigest())


if __name__ == "__main__":
    save()
