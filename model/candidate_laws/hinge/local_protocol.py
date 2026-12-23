"""Local execution of Hinge settlement and free packets. See LOCAL_PROTOCOL.md.

Tree and opening are supplied. Each successful call commits one corner,
sends one triplet or delivers one word. An unready call changes nothing.
"""

from math import prod
from operator import index

import numpy as np

from . import law


class Lane:
    """One direction of one link. Delivered words form a prefix of the FIFO."""

    def __init__(self):
        self.queue = []
        self.available = 0
        self.arrivals = []  # Observer journal. The sender never reads it.

    def deliver(self):
        if self.available == len(self.queue):
            return False
        self.arrivals.append(self.queue[self.available])
        self.available += 1
        return True

    def consume(self):
        self.available -= 1
        return self.queue.pop(0)


class LocalProtocol:
    """Hinge on the supplied screen. The three attempt methods are atomic."""

    def __init__(self, screen, opening, horizon, target=None, root=0, rank=None):
        self.screen = screen
        n, m = screen.n_homes, screen.n_corners
        self.horizon = index(horizon)
        if self.horizon < 0 or not 0 <= index(root) < m:
            raise ValueError("Expected a nonnegative horizon and a corner root")
        if rank is not None and np.shape(rank) != (m,):
            raise ValueError("Expected one rank per corner")
        self.parent, _ = law.tree(screen, root, rank)
        self.children = [[] for _ in range(m)]
        for c, p in enumerate(self.parent):
            if p >= 0:
                self.children[p].append(c)
        self.rings = [[] for _ in range(m)]
        self.parent_side = [None] * m
        for h, k in np.ndindex(n, 3):
            c = screen.homes[h, k]
            self.rings[c].append((h, k))
            if screen.homes[h, (k + 1) % 3] == self.parent[c]:
                self.parent_side[c] = (h, k)

        if target is None:
            target = np.ones(m, dtype=np.int8)
        if np.shape(target) != (m,) or not np.all(np.isin(target, [-1, 1])):
            raise ValueError("Expected one target sign per corner")
        self.target = np.array(target, dtype=np.int8, copy=True)
        if prod(map(int, self.target)) != (-1) ** screen.n_sides:
            raise ValueError("Infeasible target product")
        if np.shape(opening) != (n, 3) or not np.all(np.isin(opening, [-1, 1])):
            raise ValueError("Expected three opening signs per cell")
        self.signs = np.array(opening, dtype=np.int8, copy=True)
        if not np.array_equal(self.signs, -self.signs[screen.across, screen.back]):
            raise ValueError("Opposite cells must read opposite signs")

        self.decisions = np.zeros(m, dtype=np.int8)  # 0 pending, then the vote read at service.
        self.deposits = np.full(n, 3, dtype=np.int64)
        self.sent = [0] * n
        self.inbox = [[Lane() for _ in range(3)] for _ in range(n)]

    def commit(self, c):
        """After its children, read this ring and settle its parent link once."""
        if self.decisions[c] or not all(self.decisions[i] for i in self.children[c]):
            return False
        vote = prod(int(self.signs[h, k]) for h, k in self.rings[c])
        if vote != self.target[c]:
            if self.parent[c] < 0:
                raise RuntimeError("A feasible root cannot miss its target")
            h, k = self.parent_side[c]
            g, j = self.screen.across[h, k], self.screen.back[h, k]
            self.signs[h, k] *= -1
            self.signs[g, j] *= -1
            self.deposits[h] += 1
            self.deposits[g] += 1
        self.decisions[c] = vote
        return True

    def released(self, h):
        """These three decisions freeze the cell's signs and deposit count."""
        return all(self.decisions[c] for c in self.screen.homes[h])

    def deliver(self, h, k):
        """Deliver the oldest unseen word to cell h on its side k."""
        return self.released(h) and self.inbox[h][k].deliver()

    def send(self, h):
        """Send once from the local count, then once per complete triplet."""
        t = self.sent[h]
        if t == self.horizon or not self.released(h):
            return False
        lanes = self.inbox[h]
        if t and not all(lane.available for lane in lanes):
            return False
        s = self.screen
        outputs = [self.inbox[s.across[h, k]][s.back[h, k]] for k in range(3)]
        if any(len(lane.queue) >= 2 for lane in outputs):
            raise RuntimeError("Two-slot bound violated")
        x = [lane.consume() for lane in lanes] if t else [int(self.deposits[h])] * 3
        total = 2 * sum(x)
        for k, lane in enumerate(outputs):
            lane.queue.append(int(self.signs[h, k]) * (total - 3 * x[k]))
        self.sent[h] += 1
        return True

    def run(self):
        """One fair driver. Stop after an entire sweep changes nothing."""
        while True:
            changed = False
            for c in range(self.screen.n_corners):
                changed |= self.commit(c)
            for h in range(self.screen.n_homes):
                for k in range(3):
                    changed |= self.deliver(h, k)
                changed |= self.send(h)
            if not changed:
                return self
