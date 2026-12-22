"""A strict contact starts a clock from its two actual transfer words."""

import numpy as np
from model.candidate_laws.chime import sphere
from model.candidate_laws.unison.candidate import appointments
from model.candidate_laws.unison_strip_relay.stages import local_cost
from .meters import (
    MARK,
    SHORT,
    FULL,
    BIRTH,
    REQUEST,
    TAKE,
    RETIRED,
    REBATE,
    ACK_A,
    ACK_B,
    PLAIN,
    SIZE,
    Watches,
    require,
)


class Flight:
    def __init__(self, src, dst, a, b, graph):
        self.graph = graph
        self.x = src
        self.exit = graph[src].index(dst)
        self.sense = 1
        self.word = (a, b)
        self.arm = 0
        self.index = 0

    def move(self):
        x = self.x
        adj = self.graph
        if self.arm == 0:
            y = adj[x][self.exit]
            self.exit = (adj[y].index(x) + self.sense) % 3
        else:
            y = adj[x][(self.exit + self.sense) % 3]
            self.exit = adj[y].index(x)
        self.sense = -self.sense
        self.x = y
        self.index += 1
        mark = 0
        if self.index == self.word[self.arm]:
            self.index = 0
            mark = SHORT + self.arm
            self.arm = 1 - self.arm
        return x, y, mark


class Circuit:
    def __init__(self, x, y, a, b, graph):
        self.a = a
        self.b = b
        self.t = 0
        self.x = x
        path = []
        first = (x, y)
        while not path or (x, y) != first or len(path) % 2:
            path.append(x)
            require(len(path) <= 6 * len(graph), "unclosed flight")
            candidates = graph[y]
            # Alternate the cyclic successor and predecessor of the incoming edge.
            s = candidates.index(x)
            x, y = y, candidates[(s + (1 if len(path) % 2 else 2)) % 3]
        self.path = path

    def move(self):
        self.t += 1
        periods, r = divmod(self.t, self.a + self.b)
        displacement = periods * (self.a - self.b) + min(r, 2 * self.a - r)
        x = self.x
        self.x = self.path[displacement % len(self.path)]
        mark = FULL if not r else (SHORT if r == self.a else 0)
        return x, self.x, mark


class Meter:
    def __init__(self, src, dst, a, b, graph, inverse, side):
        self.adj = graph
        self.reverse = inverse
        self.side = side
        self.track = (Circuit if inverse else Flight)(src, dst, a, b, graph)
        self.count = 0
        self.original = a * b
        self.initial = a + b
        self.paid = self.refunded = 0
        self.words = [int(a), int(b)]
        if not inverse:
            self.inventory = [[(0, i) for i in range(a)], [(1, i) for i in range(b)]]
            self.cells = list(range(a * b))
        self.done = False
        self.x = src
        self.offset = 0

    def fire(self, amount):
        r = self.side
        old = self.words[r]
        opposite = self.words[1 - r]
        if self.reverse:
            # Solve from the refund side without using the flight tiling code.
            n = next(
                (
                    k
                    for k in range(1, opposite)
                    if k * (old + amount) == amount * opposite
                ),
                None,
            )
            if n is None:
                return 0
            self.words[r] += amount
            self.words[1 - r] -= n
            return n
        arrivals = [(self.count + 1, k) for k in range(amount)]
        extended = self.inventory[r] + arrivals
        grid = [
            self.cells[i : i + len(extended)]
            for i in range(0, len(self.cells), len(extended))
        ]
        if len(grid[-1]) != len(extended):
            return 0
        rebate = self.inventory[1 - r][len(grid) :]
        del self.inventory[1 - r][len(grid) :]
        self.inventory[r] = extended
        self.words = list(map(len, self.inventory))
        return len(rebate)

    def visit(self, out, marks, mail):
        if self.done:
            return None
        flight = self.track
        src, x, mark = flight.move()
        self.x = x
        target = out[x]
        target[MARK] = marks[x]
        target[1 + self.adj[x].index(src)] += 1
        if not mark:
            return src, x
        target[mark] += 1
        if mark != FULL:
            return src, x
        self.count += 1
        if self.reverse:
            flight.t = 0
            offset = self.offset + self.words[0] - self.words[1]
            self.offset = offset % len(flight.path)
            plus = flight.path[(self.offset + 1) % len(flight.path)]
            minus = flight.path[self.offset - 1]
        else:
            plus = self.adj[x][flight.exit]
            minus = self.adj[x][(flight.exit + flight.sense) % 3]
        require(plus != minus, "two ports")
        if self.count == 3:
            target[RETIRED] += 1
            mail.append((x, plus, ACK_A, self.words[0]))
            mail.append((x, minus, ACK_B, self.words[1]))
            self.done = True
            require(
                self.initial + self.paid == sum(self.words) + self.refunded,
                "retirement",
            )
            return src, x
        f = self.count
        target[REQUEST] += f
        g = self.fire(f)
        if g:
            self.paid += f
            self.refunded += g
            target[TAKE] += f
            mail.append((x, minus if self.side == 0 else plus, REBATE, g))
        require(self.initial + self.paid == sum(self.words) + self.refunded, "transfer")
        require(self.words[0] * self.words[1] == self.original, "interior")
        if self.reverse:
            flight.path = flight.path[self.offset :] + flight.path[: self.offset]
            self.offset = 0
            flight.a, flight.b = self.words
        else:
            flight.word = tuple(self.words)
        return src, x


class Memory:
    def __init__(self, info, reverse, side):
        require(side in (None, 0, 1), "side")
        self.width = PLAIN if side is None else SIZE
        self.side = side
        self.pending = []
        self.n = len(info["neighbors"])
        self.steps = local_cost(info)
        self.geometry = info["neighbors"]
        v, order, idx, _, _ = appointments(info)
        self.endpoints = np.array(order)[np.argsort(idx)]
        self.layers = sphere._layers(order, v, reverse)
        self.location = {tuple(p): i for i, p in enumerate(self.endpoints)}
        self.rows = []
        self.packets = []
        self.check = reverse
        self.age = np.array([int(a != 1) for a in info["initial_loads"]])
        self.watches = Watches(info, self.steps, reverse, self.width)
        self.minus = np.zeros(self.n, int)
        self.ordinary = np.array(info["initial_loads"], int)
        self.charge = self.ordinary.copy()

    def ballot(self, codes):
        launches = []
        for ids, ii, jj, ls, rs in self.layers:
            for i, j, x, y in zip(ii, jj, ls, rs):
                z = int(codes[i, x])
                before, after = divmod(z, 9)
                p, q = divmod(before, 3)
                f, g = divmod(after, 3)
                require(self.ordinary[i] == p and self.ordinary[j] == q, "opening")
                require(
                    bool(self.age[i]) == (p != 1) and bool(self.age[j]) == (q != 1),
                    "word",
                )
                self.ordinary[i], self.ordinary[j] = f, g
                if p == q and p != 1:
                    self.age[i] = self.age[j] = 1
                elif p == f:
                    continue
                elif p + q == 2:
                    home, peer = (i, j) if p == 2 else (j, i)
                    a, b = self.age[home], self.age[peer]
                    launches.append((home, peer, a, b))
                    self.age[i] = self.age[j] = 0
                else:
                    origin, dest = (i, j) if p != 1 else (j, i)
                    self.age[dest] = self.age[origin] + 1
                    self.age[origin] = 0
        return launches

    def pass_(self, codes, flux):
        lab, display = self.watches.calibrate()
        n = self.n
        events = lab[:, 4 + n :].reshape(n, self.steps, self.width)
        actual = flux.copy()
        for t in range(self.steps):
            previous, self.pending = self.pending, []
            for home, detector, kind, amount in previous:
                require(home in self.geometry[detector], "nonlocal")
                events[detector, t, MARK] = display[t, detector]
                events[
                    detector, t, kind + self.geometry[detector].index(home)
                ] += amount
            for packet in self.packets:
                if self.side is None:
                    src, dst, mark = packet.move()
                    row = events[dst, t]
                    row[MARK] = display[t, dst]
                    row[1 + self.geometry[dst].index(src)] += 1
                    if mark:
                        row[mark] += 1
                else:
                    crossing = packet.visit(events[:, t], display[t], self.pending)
                    if crossing is None:
                        continue
                    src, dst = crossing
                e = self.location[min(src, dst), max(src, dst)]
                actual[e] += 1 if dst < src else -1
        launches = self.ballot(codes)
        for src, dst, a, b in launches:
            e = self.location[min(src, dst), max(src, dst)]
            need_dir = -1 if src < dst else 1
            require(
                actual[e] - flux[e] == int(actual[e] - flux[e]) and flux[e] == need_dir,
                "strict",
            )
            actual[e] -= need_dir
            self.minus[dst] += 1
            if self.side is None:
                self.packets.append(
                    (Circuit if self.check else Flight)(src, dst, a, b, self.geometry)
                )
            else:
                self.packets.append(
                    Meter(src, dst, a, b, self.geometry, self.check, self.side)
                )
            events[src, -1, MARK] = display[-1, src]
            events[src, -1, BIRTH] += 1
        # Independently check the active sources and the signed ledger at every close.
        i, j = self.endpoints.T
        np.add.at(self.charge, i, actual.astype(int))
        np.add.at(self.charge, j, -actual.astype(int))
        require(
            np.array_equal(
                self.charge,
                self.ordinary
                - self.minus
                + np.bincount([p.x for p in self.packets], minlength=n),
            ),
            "continuity",
        )
        self.rows.append(lab)
        return actual
