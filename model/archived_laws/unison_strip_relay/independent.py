"""Direct evaluation independent of moving-register and link queues."""

from collections import defaultdict, deque
from .machine import (
    POS,
    NEG,
    TURN,
    WORK,
    REFUND,
    BANK_IN,
    BANK_OUT,
    OUT_A,
    OUT_B,
    MARK,
    FIRE,
    SENT,
    ECHO,
    PING,
    REPLY,
    SECOND,
    AGAIN,
    LATER,
    LAST,
    ACCEPT,
    ARRIVE,
    REJECT,
    RISING,
    FLASH,
    TO_SOURCE,
    TO_MIRROR,
    WIDTH,
    LEFT,
    RIGHT,
    SOURCE,
    need,
)
import numpy as np


class Independent:
    def __init__(self, info, setting, *, radar=True):
        self.radar = radar
        adj = info["neighbors"]
        todo = deque([0])
        parents = {0: None}
        while todo:
            last = todo.popleft()
            for peer in sorted(adj[last]):
                if peer not in parents:
                    parents[peer] = last
                    todo.append(peer)
        self.line = []
        while last is not None:
            self.line.insert(0, last)
            last = parents[last]
        self.n = len(adj)
        self.bytime = defaultdict(list)
        self.gains = {
            i: int(info["initial_loads"][self.line[i]]) + 1 for i in [LEFT, RIGHT]
        }
        self.t = 0
        self.design(*setting)

    def put(self, t, x, k, v=1, marked=False):
        if marked:
            self.bytime[t].append(
                (x, MARK, 20 + self.line[x] + (t // 2) * self.gains[x])
            )
        self.bytime[t].append((x, k, v))

    def design(self, r, f, mirror):
        for x in (LEFT, RIGHT):
            self.put(2, x, RISING, marked=True)
        for t, x, k in [
            (0, 0, SENT),
            (0, 23, SECOND),
            (23, 23, PING),
            (23, 23, REPLY),
            (23, 0, LATER),
            (25, 0, AGAIN),
            (46, 0, ECHO),
            (48, 23, LAST),
        ]:
            self.put(t, x, k, marked=True)
        for x in ((LEFT, RIGHT) if self.radar else ()):
            for dest, key in [(SOURCE, TO_SOURCE), (mirror, TO_MIRROR)]:
                if x == RIGHT:
                    key += 4
                self.put(abs(dest - x), dest, key)
                self.put(2 * abs(dest - x), x, key + 2, marked=True)
        self.put(0, SOURCE, FIRE)
        l, remainder = divmod(r * r, r + f)
        if remainder:
            refund = f
            R = L = r
        else:
            R, L = r + f, l
            refund = r - l
        d = R - L
        n = (mirror - SOURCE) // d if d else 0
        t = 0
        x = SOURCE
        for cycle in range(2 + 2 * n + 1):
            self.put(t + x, LEFT, FLASH + cycle, marked=True)
            self.put(t + RIGHT - x, RIGHT, FLASH + cycle, marked=True)
            if cycle:
                self.put(t, x, TURN, cycle)
            if cycle == 2:
                self.put(t, x, WORK, f)
                self.put(t, x, REJECT if remainder else ACCEPT)
                self.put(t + x, LEFT, REFUND, refund, True)
            if cycle == 2 + n and n:
                need(x == mirror, "mirror")
                self.put(t, x, BANK_IN, d)
                self.put(t + RIGHT - x, RIGHT, BANK_OUT, d, True)
            if cycle == 2 + 2 * n:
                need(x == SOURCE, "return")
                self.put(t, x, ARRIVE, cycle)
                self.put(t + x, LEFT, OUT_A, R, True)
                self.put(t + RIGHT - x, RIGHT, OUT_B, L, True)
                break
            direct = 1 if cycle < 2 + n else -1
            for sign, length in [
                (direct, r if cycle < 2 else R),
                (-direct, r if cycle < 2 else L),
            ]:
                for j in range(length):
                    t += 1
                    self.put(t, x, POS if sign > 0 else NEG)
                    x += sign

    def visit(self):
        lab = np.zeros((self.n, WIDTH), dtype="<i4")
        for x, k, v in self.bytime[self.t]:
            lab[self.line[x], k] = v
        self.t += 1
        return lab if self.radar else lab[:, :TO_SOURCE].copy()
