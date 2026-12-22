"""No initial spare. The holder debits exactly the number of verified transfers."""

from concurrent.futures import ProcessPoolExecutor
from copy import deepcopy
import gzip
from hashlib import sha256
import json
from pathlib import Path
import sys

import numpy as np

from .. import run
from ..gap.run import STOPS
from ...duet_cycle.drain import aim
from ...duet_cycle.run import event, spend
from ...duet_paid.release import contact

SEED = [20261222, 231]
SHOTS = 16384
ARCHIVE = Path(__file__).with_name("returns.gz")


def tree():
    adj = run.layout()[0]
    parent = {5: None}
    order = [5]
    for h in order:
        for i in adj[h]:
            if i not in parent:
                parent[i] = h
                order.append(i)
    return parent, order


def rotations():
    parent, order = tree()
    left = np.ones(20, int)
    for i in reversed(order[1:]):
        left[parent[i]] += left[i]
    gates = []
    for i in order[1:]:
        j = parent[i]
        s = np.sqrt(left[i] / left[j])
        gates.append((j, i, np.sqrt(1 - s * s), s))
        left[j] -= left[i]
    return gates


GATES = rotations()
G = np.sqrt([1 / 6, 1 / 6, 1 / 6, 1 / 2, 0])
AXIS = np.eye(5)[3] - G
AXIS /= np.linalg.norm(AXIS)


def apparatus(x, inverse=False):
    """Fixed real rotations. The same reflection acts on all twenty homes."""

    def turn():
        x[:] -= 2 * (x @ AXIS)[:, None] * AXIS

    if inverse:
        turn()
    for i, j, c, s in (reversed(GATES) if inverse else GATES):
        if inverse:
            s = -s
        a, b = x[i, 3], x[j, 3]
        x[i, 3], x[j, 3] = c * a - s * b, s * a + c * b
    if not inverse:
        turn()


def matching(rng):
    # Randomize the search order, then choose the pairs and orientations.
    adj = [rng.permutation(row).tolist() for row in run.layout()[0]]
    for a, b in rng.permutation(run.matching(adj)).tolist():
        yield (a, b) if rng.integers(2) else (b, a)


def sweep(sim, a, b, rng):
    op = event(sim, tuple(sorted((a, b))), int(a > b), "reserve")
    answers = []
    while True:
        reply = spend(sim, op, rng)
        answers.append(reply.hex())
        if not reply[-1]:
            return answers


def collect(edges, rng):
    loads = np.ones(20, int)
    for a, b in edges:
        loads[a], loads[b] = 2, 0
    sim = run.Joint(loads)
    sim.reserve2.fill(6)
    sim.energy2 = sim.total()
    hands = np.tile(np.eye(5, dtype=complex)[4], (20, 1))
    for a, b in edges:
        aim(sim, (a, b), 1)
        hands[[a, b]] = sim.hands[[a, b]]
    sim.hands[:] = hands
    strict = [contact(sim, "strict", a, b, rng) for a, b in edges]
    run.seal(sim)
    parent, order = tree()
    payments = [
        (i, parent[i], sweep(sim, i, parent[i], rng)) for i in reversed(order[1:])
    ]
    peer = order[1]
    measured = sweep(sim, 5, peer, rng)
    amount = len(measured) - 1
    undo = [run.transfer(sim, peer, 5, rng).hex() for _ in range(amount)]
    return sim, amount, dict(strict=strict, payments=payments, measured=measured, undo=undo)


def opening(edges, rng):
    sim, amount, bills = collect(edges, rng)
    sim.debit(amount, 5)
    run.seal(sim)
    assert np.all(sim.reserve2 == 6) and np.max(abs(sim.hands[:, :4])) < 1e-12
    for i in range(20):
        end = deepcopy(sim)
        end.deposit(i)
        run.seal(end)
        assert np.array_equal(end.reserve2 - sim.reserve2, amount * np.eye(20)[i])
    return sim, bills


def probabilities(sim, stops):
    x = np.zeros((20, 5), complex)
    x[5, 3] = 1
    apparatus(x)
    v = sim.directions()
    phases = run.twist(0)
    out = {}
    for n in range(max(stops) + 1):
        if n in stops:
            y = x.copy()
            apparatus(y, inverse=True)
            prob = abs(y.ravel()) ** 2
            assert abs(prob.sum() - 1) < 2e-11
            out[n] = prob / prob.sum()
        if n < max(stops):
            x = run.step(x, v, phases)
    return out


def panel(job):
    index, m = job
    rng = np.random.default_rng([*SEED, index, 1])
    edges = list(matching(rng))[:m]
    sim, bills = opening(edges, rng)
    out = probabilities(sim, sorted(set(STOPS) | {23}))
    books = [dict(slots=[]) for _ in range(20)]
    digests = []
    for n in STOPS:
        stream = np.random.default_rng([*SEED, index, 2, n])
        counts, digest = run.draw(out[n], SHOTS, stream)
        for book, row in zip(books, counts, strict=True):
            book["slots"].append(row)
        digests.append(digest)
    hit = int(rng.choice(100, p=out[23]))
    h = hit // 5
    sim.deposit(h)
    run.seal(sim)
    books[h]["redemption"] = [hit, run.empty(sim, h, rng)]
    all_books = run.publish(
        [json.dumps(b, separators=(",", ":")).encode() for b in books]
    )
    return dict(
        books=[json.loads(all_books[i]) for i in range(20)],
        bills=bills,
        digests=digests,
    )


def save(workers, path=ARCHIVE):
    if not __debug__:
        raise RuntimeError("Enable accounting checks")
    jobs = list(enumerate(np.random.default_rng(SEED).permutation(11).tolist()))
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
