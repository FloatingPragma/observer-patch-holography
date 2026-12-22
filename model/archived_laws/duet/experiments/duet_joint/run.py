"""A change in the five weights, with the original full payment and hand comparisons."""

from concurrent.futures import ProcessPoolExecutor
from copy import deepcopy
import gzip
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
import sys

import numpy as np

from ..duet_cycle.face.execute import transfer
from ..duet_cycle.memory import step, twist
from ..duet_cycle.run import Cycle, layout, publish, seal
from ..duet_paid.meter import matching
from ..duet_watch.balance.run import draw, empty, prepare
from ..duet_watch.run import survey

SHOTS = 2**23
LATE = (7, 23, 59)
REMOTE = 65536
ARCHIVE = Path(__file__).with_name("contacts.gz")
MATCH = matching(layout()[0])
PARTNER = dict(MATCH + [(b, a) for a, b in MATCH])


class Joint(Cycle):
    def directions(self):
        if not self.occupied:
            raise ValueError("Missing packet")
        rates = []
        costs = []
        for i in range(20):
            prices, _ = self.readiness_prices(i, self.store_levels(i))
            credited = [(n + self.flying / 2, m) for n, m in prices]
            p, q = (
                self.readiness_amplitudes(rows)[0][4] for rows in (prices, credited)
            )
            rates.append(p)
            costs.append(np.log(p / q))
        p = np.array(rates)
        q = 1 / (1 / p[:, None] + 1 / p[layout()[0]])
        contacts = p[:, None] * q / 3
        odd = (p * np.array(costs) / 2) ** 2
        return np.sqrt(np.column_stack([contacts, 1 - contacts.sum(axis=1) - odd, odd]))


def opening(rng, sender, w, moved):
    reserves = np.full(20, 6)
    reserves[PARTNER[0]] += 16
    edges = [(a, b, -1) for a, b in MATCH]
    sim, bills = prepare(rng, edges, reserves, sender, w, law=Joint)
    routes = [transfer(sim, 0, 13, rng).hex() for _ in range(16)] if moved else []
    seal(sim)
    assert np.max(abs(sim.hands[:, :4])) < 1e-12
    if moved:
        for i in range(20):
            end = deepcopy(sim)
            end.deposit(i)
            seal(end)
            assert np.array_equal(end.reserve2 - sim.reserve2, w * np.eye(20)[i])
    return sim, dict(strict=bills, spare=routes)


def release(sim, sender, stops):
    x = np.zeros((20, 5), complex)
    x[sender, layout()[0][sender].index(PARTNER[sender])] = 1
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


def panel(setting):
    moved, w = setting
    books = [dict(early=[], late=[], faces={}) for _ in range(20)]
    history = []
    for sender in range(20):
        seed = [20261222, 229, moved, w, sender]
        rng = np.random.default_rng(seed)
        sim, receipt = opening(rng, sender, w, moved)
        history.append(receipt)
        if not sender:
            reference = sim.directions()
        else:
            assert np.array_equal(sim.directions(), reference)
        probs = release(sim, sender, [1, *LATE] if sender == 5 else [1])
        for n, prob in probs.items():
            stream = np.random.default_rng([*seed, n])
            counts, digest = draw(prob, SHOTS if n == 1 else REMOTE, stream)
            for book, row in zip(books, counts, strict=True):
                book["early" if n == 1 else "late"].append(row)
            receipt.setdefault("digests", []).append(digest)
        if sender == 5:
            survey(sim, rng, books, 512)
            slot = int(rng.choice(100, p=probs[23]))
            h = slot // 5
            baseline = empty(deepcopy(sim), h, rng)
            sim.deposit(h)
            seal(sim)
            books[h]["offers"] = [slot, baseline, empty(sim, h, rng)]
    copies = publish([json.dumps(b, separators=(",", ":")).encode() for b in books])
    return dict(history=history, books=[json.loads(copies[h]) for h in range(20)])


def save(workers, path=ARCHIVE):
    if not __debug__:
        raise RuntimeError("Enable accounting checks")
    with ProcessPoolExecutor(workers) as pool:
        out = json.dumps(
            list(pool.map(panel, product((0, 1), (0, 8, 32)))), separators=(",", ":")
        ).encode()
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
