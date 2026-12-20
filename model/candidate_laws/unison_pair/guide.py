"""Neutral service over finite links. The final law remains open."""

from itertools import product, cycle
import numpy as np
from .tickets import Store, strike, bounce, ports, itinerary, inventory, require
from collections import Counter
from .experiment import route

DEPTHS = (1, 3, 14, 15, 16)
TRIPS = tuple(product(DEPTHS, (False, True), (4, 12)))
QUESTIONS = tuple(product(DEPTHS, (False, True), range(4)))
SENT, USED, BEGIN, REFUND, CLOCK, MIRROR, PAID, FINISH, POS, NEG, BEAM = range(11)


class Link:
    """A local one-way register. It exposes a packet at a home only upon delivery."""

    def __init__(self, width, packet):
        require(width > 0, "empty link")
        self.free = width
        self.job = cycle(itinerary(packet))
        self.advanced = 0
        self.level = width
        self.clock = 0

    def advance(self):
        motion, _, mark = next(self.job)
        self.clock += int(mark is not None)
        self.free -= abs(motion)
        if self.free:
            return False
        self.free = self.level
        self.advanced += 1
        return True


def free(h):
    return Link(h, [Store().prepare(1, 0)])


class Travel:
    def __init__(self, graph, path, h, amount, *, enroll=False):
        self.path = path
        self.width = h
        self.bank = Store()
        self.early = False
        self.body = [] if enroll else [self.bank.prepare(1, 1) for _ in range(4)]
        self.pump = self.bank.take(amount)
        self.reserve = self.bank.take(16)
        self.start, self.end = path[0], path[-1]
        self.minus, self.plus = sorted(set(graph[self.start]) - {path[1]})
        self.bank_home = min(set(graph[self.end]) - {path[-2]})
        self.status = "issue"
        self.emitted = []
        self.received = []
        self.watch = 0

    def emit(self, home, kind, data):
        self.emitted.append((free(self.width), home, kind, data))

    def visit(self, out, codes=None):
        todo = []
        for link, home, k, items in self.emitted:
            if link.advance():
                out[home, k] = len(items)
                self.received.append(items)
            else:
                todo.append((link, home, k, items))
        self.emitted = todo
        if self.status == "issue":
            if codes is not None and self.early:
                self.preparation = codes[self.start].copy()
            out[self.minus, SENT] = len(self.pump)
            out[self.bank_home, BEAM] = len(self.reserve)
            self.link = free(self.width)
            self.status = "injection"
        elif self.status != "done" and self.link.advance():
            if self.status == "injection":
                if not self.body:
                    for word in (self.preparation if self.early else codes[self.start]):
                        if word // 3 % 3 == word % 3:
                            self.body.extend([self.bank.prepare(1, 1), self.bank.prepare(1, 1)])
                if self.body:
                    self.body, excess, self.pump = strike(self.body, self.pump)
                    self.emit(self.minus, REFUND, excess)
                    self.link = Link(self.width, self.body)
                    self.status = "out"
                    out[self.start, BEGIN] = 1
                else:
                    self.status = "done"
                if codes is None:
                    require(len(self.pump) == 0, "spare")
                else:
                    out[self.start, 11] = 1 + len(self.pump)
            else:
                j = self.link.advanced if self.status == "out" else -1 - self.link.advanced
                h = self.path[j]
                out[h, CLOCK] = 1 + self.watch + self.link.clock
                if self.link.advanced == len(self.path) - 1:
                    if self.status == "out":
                        self.watch += self.link.clock
                        self.body, beam, self.reserve = bounce(self.body, self.reserve)
                        out[h, MIRROR] = 1
                        out[h, USED] = len(self.reserve)
                        self.emit(self.bank_home, PAID, beam)
                        self.link = Link(self.width, self.body)
                        self.status = "back"
                    else:
                        out[h, FINISH] = 1
                        r, l, c, d = ports(self.body)
                        self.emit(self.plus, POS, r)
                        self.emit(self.minus, NEG, l)
                        self.received.extend((c, d))
                        self.body = []
                        self.status = "done"
        assets = inventory(
            self.body, self.pump, self.reserve, *self.received, *(a[-1] for a in self.emitted)
        )
        require(assets == Counter(range(self.bank.cursor)), "transfer")


class Return:
    def __init__(self, h, path, setting):
        self.h = h
        self.path = path
        self.anchor = 0
        self.setting = setting
        self.status = "waiting"

    def visit(self, row, watch):
        s, t = self.path[0], self.path[-1]
        if self.setting == 3:
            return
        if self.status == "waiting":
            if watch[s] == ((2, 7, 70) if s == self.anchor else (4, 10, 78))[self.setting]:
                self.link = free(self.h)
                self.status = "out"
                row[s, 0] = 1
            return
        if self.status in ("out", "back") and self.link.advance():
            if self.link.advanced == 1:
                row[self.path[1], 4 if self.status == "out" else 5] = 1
                return
            if self.status == "back":
                row[s, 3] = 1
                self.status = "end"
                return
            row[t, 1] = 1
            self.status = "dwell"
            self.deadline = watch[t] + (0, 2, 1)[self.setting]
        if self.status == "dwell" and watch[t] == self.deadline:
            row[t, 2] = 1
            self.status = "back"
            self.link = free(self.h)


def path_for(graph, origin):
    if origin == 0:
        return route(graph)[:3]
    b = min(graph[origin])
    return [origin, b, min(set(graph[b]) - {origin})]


class OffsetGuide:
    blind = False
    early = False
    anchor = 0

    def __init__(self, info):
        graph = info["neighbors"]
        line = path_for(graph, self.anchor)
        places = lambda reverse: line[::-1] if reverse else line
        self.clocks = [cycle(itinerary([Store().prepare(1, 1)])) for _ in graph]
        self.watch = np.zeros(len(graph), dtype="<i4")
        self.gain = None
        if self.blind:
            self.trips = [
                Travel(graph, places(rev), 15, 12, enroll=True)
                for rev in (False, True)
                for _ in range(20)
            ]
            questions = product((1, 15), (False, True), range(4))
            self.stride = 12
        else:
            self.trips = [Travel(graph, places(rev), h, n) for h, rev, n in TRIPS]
            questions = QUESTIONS
            self.stride = 11
        self.returns = [Return(h, places(rev), k) for h, rev, k in questions]
        for job in self.trips:
            job.early = self.early
        for signal in self.returns:
            signal.anchor = self.anchor
        self.first = 1 + self.stride * len(self.trips)

    def act(self, codes):
        data = np.zeros((len(self.watch), self.first + 6 * len(self.returns)), dtype="<i4")
        for i, watch in enumerate(self.clocks):
            self.watch[i] += int(next(watch)[-1] is not None)
        if self.gain is None:
            self.gain = 2 + codes[:, 0].astype(int) % 5
            self.gain[self.anchor] = 1
            self.origin = 70 + codes[:, 1].astype(int)
        for i, job in enumerate(self.trips):
            if self.blind:
                # The setup prescribes the same local arming ordinal.
                # No home needs the other station's watch reading.
                wait = 1 + i % 20
                require(
                    (self.watch[job.minus] >= wait)
                    == (self.watch[job.start] >= wait)
                    == (self.watch[job.bank_home] >= wait),
                    "missed setup",
                )
                if self.watch[job.start] < wait:
                    continue
            j = 1 + i * self.stride
            job.visit(data[:, j : j + self.stride], codes if self.blind else None)
        for i, pulse in enumerate(self.returns):
            j = self.first + 6 * i
            pulse.visit(data[:, j : j + 6], self.watch)
        seen = np.any(data[:, 1:], axis=1)
        data[seen, 0] = (self.origin + self.gain * self.watch)[seen]
        return data


class Blind(OffsetGuide):
    blind = True


class Stored(Blind):
    early = True


class Distant(Stored):
    anchor = 208
