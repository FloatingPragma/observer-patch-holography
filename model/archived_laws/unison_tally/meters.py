"""Each home reports clock marks at actual events only."""

from collections import deque
import numpy as np


def require(test, why):
    if not test:
        raise ArithmeticError(why)


# Four fixed mark fields are local challenge, second echo, challenge from
# home 0, and latest close. Then N individual return marks and all active
# arrivals and receipts without any transmitted identity field.
OPEN, OTHER, FROM_ZERO, CLOSE = range(4)
MARK, LEFT, RIGHT, CENTRE, SHORT, FULL, BIRTH = range(7)
# Issued tickets, accepted tickets, two release ports or refund counts.
REQUEST, TAKE, RETIRED = 7, 8, 9
REBATE, ACK_A, ACK_B = 10, 13, 16
PLAIN = 7
SIZE = 19


class Watches:
    def __init__(self, info, steps, reverse, width):
        self.width = width
        graph = info["neighbors"]
        self.edges = np.array(graph)
        n = self.n = len(graph)
        self.origin = 1000 + np.array(info["ballots"])
        self.gain = 1 + np.array(info["initial_loads"])
        self.steps = steps
        self.check = reverse
        self.display = self.origin.copy()
        self.index = 0
        if reverse:
            lengths = []
            for h in range(n):
                path = {h: 0}
                todo = deque([h])
                while todo:
                    i = todo.popleft()
                    for j in graph[i]:
                        if j not in path:
                            path[j] = path[i] + 1
                            todo.append(j)
                lengths.append([path[j] for j in range(n)])
            self.delay = np.array(lengths)
        else:
            # One quiet challenge every other opportunity. The second hand
            # launches a separate pulse after one local wait.
            self.returns = np.zeros((n, 2), dtype=int)
            self.away = [[], []]
            self.mail = [[], []]
            # Each node keeps only first deliveries and their predecessor.
            self.parent = np.full((n, n), -1, dtype=np.int32)
            self.front = np.eye(n, dtype=bool)
            self.route = (np.array([], int),) * 3

    def calibrate(self):
        n = self.n
        pending = self.index
        lab = np.zeros((n, 4 + n + self.steps * self.width), dtype="<i4")
        marks = np.zeros((self.steps, n), dtype="<i4")
        homes = np.arange(n)
        if self.check:
            ticks = np.arange(pending + 1, pending + 1 + self.steps)
            marks[:] = self.origin + np.maximum(0, ticks[:, None] - 1) * self.gain

            def ready(k):
                return (pending < k) & (k <= ticks[-1])

            for lane, k in [(OPEN, 2), (OTHER, 3), (FROM_ZERO, 2 + self.delay[:, 0])]:
                lab[:, lane] = np.where(ready(k), self.origin + (k - 1) * self.gain, 0)
            k = 2 + 2 * self.delay
            lab[:, 4 : 4 + n] = np.where(
                ready(k), self.origin[:, None] + (k - 1) * self.gain[:, None], 0
            )
            self.index = int(ticks[-1])
        else:
            for i in range(self.steps):
                self.index += 1
                t = self.index
                if t == 1:
                    # The first wave left each home at opening. Its
                    # immediate neighbour returns it at this opportunity.
                    self.away[0] = [(h, self.edges[h, 0]) for h in homes]
                for arm in (0, 1):
                    newly = []
                    for destination, source in self.mail[arm]:
                        self.returns[destination, arm] += 1
                        newly.append((destination, source))
                    self.mail[arm] = self.away[arm]
                    self.away[arm] = newly
                if t == 1:
                    self.away[1] = [(h, self.edges[h, 1]) for h in homes]
                self.display = self.origin + self.gain * self.returns.sum(axis=1)
                marks[i] = self.display
                if t == 2:
                    lab[:, OPEN] = self.display
                    lab[0, FROM_ZERO] = self.display[0]
                    self.parent[homes, homes] = homes
                    lab[homes, 4 + homes] = self.display
                if t == 3:
                    lab[:, OTHER] = self.display
                if t <= 2:
                    continue
                if not self.front.any() and not len(self.route[0]):
                    continue
                # One physical hop for each outstanding answer.
                at, who, to = self.route
                dest = self.parent[at, who]
                require(np.all(dest >= 0), "no return route")
                arrived = dest == who
                lab[who[arrived], 4 + to[arrived]] = self.display[who[arrived]]
                # Simultaneous anonymous relays. Select the first slot on ties.
                packets = self.front[self.edges]
                fresh = packets.any(axis=1) & (self.parent < 0)
                hit, origin = np.nonzero(fresh)
                slot = packets[hit, :, origin].argmax(axis=1)
                self.parent[hit, origin] = self.edges[hit, slot]
                reached = hit[origin == 0]
                lab[reached, FROM_ZERO] = self.display[reached]
                self.front = fresh
                self.route = tuple(
                    np.r_[old[~arrived], add]
                    for old, add in zip((dest, who, to), (hit, origin, hit))
                )
        lab[:, CLOSE] = marks[-1]
        return lab, marks
