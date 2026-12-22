"""Independent repairs, receiver reports, clocks and spendable credits."""

from concurrent.futures import ProcessPoolExecutor
from copy import deepcopy
import gzip
from hashlib import sha256
import json
from pathlib import Path
import sys

import numpy as np

from ...duet_cycle.drain import aim
from ...duet_cycle.memory import step, twist
from ...duet_cycle.run import Cycle, event, layout, publish, seal, spend
from ...duet_paid.release import contact
from ..run import survey

SEED = [20261222, 227]
PAIRS = (
    (1, 0, 2),
    (0, 1, 4),
    (2, 3, 9),
    (15, 5, 6),
    (16, 7, 11),
    (17, 8, 12),
    (11, 10, 16),
    (12, 13, 17),
    (10, 14, 15),
    (9, 18, 19),
)
SHOTS = 2**21
REMOTE = 65536
LATE = (17, 43, 123)
ARCHIVE = Path(__file__).with_name("releases.gz")


def prepare(rng, edges, reserves, sender, payment, law=Cycle):
    loads = np.ones(20, int)
    for a, b, sign in edges:
        loads[a] += sign
        loads[b] -= sign
    sim = law(loads)
    sim.reserve2[:] = reserves
    # A strict pair exchanges the two reserve holdings before settling.
    source = next((a + b - sender for a, b, _ in edges if sender in (a, b)), sender)
    sim.reserve2[source] += payment
    sim.energy2 = sim.total()
    hands = np.tile(np.eye(5, dtype=complex)[4], (20, 1))
    for a, b, sign in edges:
        aim(sim, (a, b), sign)
        hands[[a, b]] = sim.hands[[a, b]]
    sim.hands[:] = hands
    bills = [
        contact(sim, "strict", *((a, b) if sign > 0 else (b, a)), rng)
        for a, b, sign in edges
    ]
    seal(sim)
    assert np.max(abs(sim.hands[:, :4])) < 1e-12
    sim.debit(payment, sender)
    seal(sim)
    for h in range(20):
        end = deepcopy(sim)
        end.deposit(h)
        seal(end)
        assert np.array_equal(end.reserve2 - sim.reserve2, payment * np.eye(20)[h])
    return sim, bills


def probabilities(sim, launch, stops):
    sender, a, b = launch
    adj = layout()[0]
    x = np.zeros((20, 5), complex)
    x[sender, [adj[sender].index(a), adj[sender].index(b)]] = np.array(
        [1, -1]
    ) / np.sqrt(2)
    v = sim.directions()
    phases = twist(0)
    out = {}
    for n in range(1, max(stops) + 1):
        x = step(x, v, phases)
        if n in stops:
            prob = abs(x.ravel()) ** 2
            assert abs(prob.sum() - 1) < 1e-12
            out[n] = prob / prob.sum()
    return out


def draw(prob, n, rng):
    outcomes = rng.choice(100, n, p=prob).astype(np.uint8)
    counts = np.bincount(outcomes, minlength=100).reshape(20, 5)
    return counts.tolist(), sha256(outcomes.tobytes()).hexdigest()


def empty(sim, h, rng):
    a = layout()[0][h][0]
    op = event(sim, tuple(sorted((h, a))), int(h > a), "reserve")
    answers = []
    while True:
        reply = spend(sim, op, rng)
        answers.append(reply.hex())
        if not reply[-1]:
            seal(sim)
            return answers


def panel(job):
    index, w = job
    rng = np.random.default_rng([*SEED, index, 1])
    reserves = rng.integers(6, 15, 20)
    edges = []
    used = set()
    for a, b in rng.permutation(Cycle(np.ones(20, int)).mesh.pair).tolist():
        if used.isdisjoint([a, b]):
            edges.append((a, b, int(rng.choice([-1, 1]))))
            used.update([a, b])
            if len(edges) == 4:
                break
    assert len(edges) == 4
    books = [dict(early=[], late=[], faces={}) for _ in range(20)]
    bills = []
    digests = []
    for j, launch in enumerate(PAIRS):
        sim, repairs = prepare(rng, edges, reserves, launch[0], w)
        bills.append(repairs)
        if not j:
            prices = sim.directions()
        else:
            assert np.array_equal(sim.directions(), prices)
        probs = probabilities(sim, launch, [2] if j else [2, *LATE])
        for stop, p in probs.items():
            n = SHOTS if stop == 2 else REMOTE
            stream = np.random.default_rng([*SEED, index, 2, j, stop])
            rows, digest = draw(p, n, stream)
            digests.append(digest)
            for book, row in zip(books, rows, strict=True):
                book["early" if stop == 2 else "late"].append(row)
        if not j:
            survey(sim, rng, books, 256)
            slot = int(rng.choice(100, p=probs[17]))
            h = slot // 5
            baseline = empty(deepcopy(sim), h, rng)
            sim.deposit(h)
            seal(sim)
            credited = empty(sim, h, rng)
            books[h]["offers"] = [slot, baseline, credited]
    copies = publish([json.dumps(b, separators=(",", ":")).encode() for b in books])
    return dict(
        edges=edges,
        opening=reserves.tolist(),
        repairs=bills,
        digests=digests,
        books=[json.loads(copies[h]) for h in range(20)],
    )


def save(workers, path=ARCHIVE):
    if not __debug__:
        raise RuntimeError("Enable accounting checks")
    jobs = list(enumerate(np.random.default_rng(SEED).permutation(33).tolist()))
    with ProcessPoolExecutor(workers) as pool:
        out = json.dumps(list(pool.map(panel, jobs)), separators=(",", ":")).encode()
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
