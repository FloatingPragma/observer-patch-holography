"""Set the entire payment from successful transfers following a cancellation."""

from concurrent.futures import ProcessPoolExecutor
import gzip
from hashlib import sha256
from itertools import product
import json
from pathlib import Path

import numpy as np

from ...openwave.face_signal import available
from ..duet_paid.meter import distances
from .run import Cycle, duet, flight, layout, publish, seal

MOVES = (((0, 7), (1, 17), (3, 12), (4, 13), (5, 14)), ((5, 0), (19, 1)))
STOPS = (1, 2, 4, 8, 16, 24, 32, 48, 64)
TRIES = 192
ARCHIVE = Path(__file__).with_name("drain.gz")
EXTRA = ARCHIVE.with_name("extra.gz")
FOLLOWUP = (36,)


def aim(sim, path, sign):
    """Undo the prescribed upper turns in the opening, before any questions."""
    sim.hands[:] = np.eye(5)[4]
    traveller = np.eye(5, dtype=complex)
    for a, b in available.steps(path):
        op = available.move(sim, a, b, sign)
        turn = duet.pulse(int(sim.mesh.port[op.index]), (2 * op.choice - 1) * np.pi / 6)
        forward = turn if a < b else turn.conj().T
        sim.hands[b] = forward[:, 4]
        traveller = forward @ traveller
    sim.hands[path[0]] = traveller.conj().T[:, 4]


def inward(i, root):
    d = distances(root)
    return min(h for h in layout()[0][i] if d[h] < d[i])


class Trail(available.Run):
    """Use the existing offer and receipt protocol on Cycle, including all waits."""

    def __init__(self, index, sign, rng):
        self.rng, self.sign = rng, sign
        self.history, self.written = [], set()
        path = (available.A, available.B)[index]
        loads = np.ones(20, int)
        loads[4] += sign
        loads[5] -= sign
        self.s = s = Cycle(loads)
        s.reserve2.fill(6)
        s.reserve2[4] += 7
        s.reserve2[list(path[1:])] += 1
        s.energy2 = s.total()
        aim(s, path, sign)
        self.source(path)
        for f, h in ((10, 4), (7, 3), (1, 1), (0, 0)):
            self.release(f, h)
        for a, b in MOVES[index]:
            for _ in range(2):
                i = a
                while i != b:
                    j = inward(i, b)
                    if not self.pay(i, j):
                        raise ValueError("Missing funds on the prescribed route")
                    i = j
        seal(s)
        assert np.max(abs(s.hands[:, :3])) < 1e-12
        prices = [s.incident(i) + int(s.reserve2[i]) - 6 for i in range(20)]
        assert prices == [
            1 if i in (4, 5) else 2 if i in (0, 1, 7, 17, 12, 13, 14, 19) else 0
            for i in range(20)
        ]

    def drain(self):
        d = distances(1)
        for i in sorted(range(20), key=lambda j: (-d[j], j)):
            if i != 1:
                parent = inward(i, 1)
                while self.pay(i, parent):
                    pass
        self.start = len(self.history)
        w = 0
        while self.pay(1, 5):
            w += 1
        self.stop = len(self.history)
        self.s.debit(w)
        seal(self.s)
        assert (
            np.all(self.s.reserve2 == 6)
            and max(self.s.incident(i) for i in range(20)) <= 2
        )
        return w


def panel(setting, trials=TRIES):
    index, sign, n = setting
    rng = np.random.default_rng([20261222, 223, index, sign + 1, n])
    packets = []
    signs = [bytearray() for _ in range(20)]
    for j in range(trials):
        trail = Trail(index, sign, rng)
        w = trail.drain()
        s = trail.s
        if not j:
            prices = s.electric.copy(), w
            prob = flight(s.directions(), 0, n)
        else:
            assert np.array_equal(prices[0], s.electric) and prices[1] == w
        hit = int(rng.choice(40, p=prob))
        s.deposit(hit % 20)
        seal(s)
        signs[hit % 20].append(int(hit >= 20))
        rows = [
            [
                r["kind"],
                r["index"],
                r["choice"],
                r["outcome"],
                [a["answer"] for a in answers],
            ]
            for r, answers in trail.history
        ]
        packets.append([trail.start, hit, rows])
    books = publish(signs)
    return [sum(sum(b) for b in books.values()), packets]


def save(workers, path=ARCHIVE, stops=STOPS):
    if not __debug__:
        raise RuntimeError("Enable accounting checks")
    with ProcessPoolExecutor(workers) as pool:
        data = list(pool.map(panel, product(range(2), (-1, 1), stops)))
    raw = json.dumps(data, separators=(",", ":")).encode()
    if path.exists():
        if gzip.decompress(path.read_bytes()) != raw:
            raise ValueError("Different survey")
    else:
        path.parent.mkdir(parents=True, exist_ok=True)
        with path.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    print(len(raw), sha256(raw).hexdigest())


if __name__ == "__main__":
    from argparse import ArgumentParser

    parser = ArgumentParser()
    parser.add_argument("workers", type=int)
    parser.add_argument("path", nargs="?", type=Path)
    parser.add_argument("--extra", action="store_true")
    args = parser.parse_args()
    if args.extra:
        save(args.workers, args.path or EXTRA, FOLLOWUP)
    else:
        save(args.workers, args.path or ARCHIVE)
