"""One local operation at each admitted comparison in a full settlement."""

from collections import Counter, deque
from itertools import cycle, product
import numpy as np
from .tickets import Store, ports, strike, bounce, itinerary, inventory, require
from ..unison_spindle.law import Spindle
from ..unison_loom import law as loom
from ..unison import versions

# The arms name distinct physical preparations and separate instruments.
ARMS = (
    "rest",
    "one",
    "two",
    "back_one",
    "back_two",
    "contact",
    "early",
    "tally",
    "mixed",
    "short",
    "empty",
)
(
    FIRE,
    UNUSED,
    REFUND,
    START,
    STEP,
    TURN,
    HIT,
    ORIENT,
    EXCHANGE,
    END,
    PLUS,
    MINUS,
    ARRIVAL,
    LEFTOVER,
    DEPOT,
) = range(15)
WIDTH = 15
RANGES = tuple(product((6, 15), (False, True), (0, 1, 2, 3)))
OFFSET = 1 + len(ARMS) * WIDTH
NCOL = OFFSET + 4 * len(RANGES)


def route(graph):
    paths = {0: [0]}
    q = deque([0])
    while q:
        i = q.popleft()
        if len(paths[i]) == 16:
            return paths[i]
        for j in sorted(graph[i]):
            if j not in paths:
                paths[j] = paths[i] + [j]
                q.append(j)
    raise ValueError("short path")


class Pulse:
    def __init__(self, line, setting):
        self.line = line
        self.setting = setting
        self.at = 0
        self.sending = False
        self.waiting = None
        self.done = False
        self.armed = False

    def visit(self, out, clock):
        if self.done or self.setting == 3:
            return
        if not self.armed:
            if clock[self.line[0]] != (2, 7, 40)[self.setting]:
                return
            self.armed = True
            self.sending = True
            out[self.line[0], 0] = 1
            return
        if self.sending:
            self.at += 1
            if self.at < len(self.line) - 1:
                return
            out[self.line[-1], 1] = 1
            self.sending = False
            self.waiting = clock[self.line[-1]] + (0, 2, 1)[self.setting]
        if self.waiting is not None:
            if clock[self.line[-1]] == self.waiting:
                out[self.line[-1], 2] = 1
                self.waiting = None
            return
        self.at -= 1
        if not self.at:
            out[self.line[0], 3] = 1
            self.done = True


class Packet:
    def __init__(self, name, graph, line):
        self.name = name
        self.bank = Store()
        self.form = "fire"
        self.reserved = {}
        self.pending = []
        self.received = []
        self.matter = []
        self.origin = 0
        self.lane = line
        if name.startswith("back"):
            self.lane = line[: (7 if name == "back_one" else 16)][::-1]
            self.origin = self.lane[0]
        self.where = 0
        local = sorted(set(graph[self.origin]) - {self.lane[1]})
        self.plus = local[0]
        self.minus = local[1]
        self.mirrors = {}
        for j in (6, 15):
            if j < len(self.lane):
                h = self.lane[j]
                station = min(set(graph[h]) - set(self.lane))
                self.mirrors[h] = station
        self.order = "first" if name == "early" else "even"
        self.clock = "all" if name == "tally" else "mixed"

    def stage(self):
        self.steps = deque(itinerary(self.matter, self.order, self.clock))

    def verify(self):
        tracked = inventory(
            self.matter,
            self.pump,
            *self.reserved.values(),
            *self.received,
            *(x[2] for x in self.pending)
        )
        require(tracked == Counter(range(self.bank.cursor)), "lost or double-spent ticket")

    def visit(self, out, codes):
        # Pending beams travel one link to the independent counters.
        for h, c, items in self.pending:
            out[h, c] += len(items)
            self.received.append(items)
        self.pending = []
        if self.form == "done":
            self.verify()
            return
        if self.name == "empty":
            return
        if self.form == "fire":
            if self.name == "mixed":
                self.matter = [
                    self.bank.prepare(a, b) for a, b in [(1, 1), (1, 1), (2, 0), (1, 0), (1, 0)]
                ]
            else:
                self.matter = [self.bank.prepare(1, 1) for _ in range(4)]
            if self.name == "contact":
                # The first encounter leaves the partner with more than the injector.
                word = int(codes[self.minus, 0])
                amount = 12 if word % 3 > word // 3 % 3 else 4
            elif self.name in ("rest", "mixed", "short"):
                amount = 3 if self.name == "short" else 0
            elif self.name in ("one", "back_one"):
                amount = 4
            else:
                amount = 12
            self.pump = self.bank.take(amount)
            out[self.minus, FIRE] = amount
            for h, station in self.mirrors.items():
                self.reserved[h] = self.bank.take(16)
                out[station, DEPOT] = 16
            self.form = "assembly"
        elif self.form == "assembly":
            out[self.origin, ARRIVAL] = len(self.pump)
            self.matter, back, self.pump = strike(self.matter, self.pump)
            out[self.origin, UNUSED] = len(self.pump)
            self.pending.append((self.minus, REFUND, back))
            out[self.origin, START] = 1
            self.form = "out"
            self.stage()
        else:
            direction, unit, mark = self.steps.popleft()
            self.where += direction
            require(0 <= self.where < len(self.lane), "guide ended")
            h = self.lane[self.where]
            out[h, STEP] = 1
            out[h, TURN] = int(mark is not None)
            out[h, ORIENT] = direction
            if not self.steps:
                if self.form == "out" and self.where:
                    out[h, HIT] = 1
                    self.matter, beam, self.reserved[h] = bounce(self.matter, self.reserved[h])
                    self.pending.append((self.mirrors[h], EXCHANGE, beam))
                    out[h, LEFTOVER] = len(self.reserved[h])
                    self.form = "in"
                    self.stage()
                else:
                    require(h == self.origin, "failed reunion")
                    out[h, END] = 1
                    r, l, c, d = ports(self.matter)
                    self.pending.extend([(self.plus, PLUS, r), (self.minus, MINUS, l)])
                    self.received.extend([c, d])
                    self.matter = []
                    self.form = "done"
        self.verify()


class Bench:
    def __init__(self, info):
        graph = info["neighbors"]
        line = route(graph)
        self.bodies = [Packet(name, graph, line) for name in ARMS]
        self.radar = []
        for length, reverse, setting in RANGES:
            places = line[: length + 1]
            self.radar.append(Pulse(places[::-1] if reverse else places, setting))
        self.quiet = [cycle(itinerary([Store().prepare(1, 1)])) for _ in graph]
        self.clock = np.zeros(len(graph), dtype="<i4")

    def act(self, codes):
        row = np.zeros((len(self.clock), NCOL), dtype="<i4")
        for i, watch in enumerate(self.quiet):
            step, _, mark = next(watch)
            require(step == 0, "quiet")
            self.clock[i] += int(mark is not None)
        row[:, 0] = self.clock
        for j, body in enumerate(self.bodies):
            k = 1 + WIDTH * j
            body.visit(row[:, k : k + WIDTH], codes)
        for j, pulse in enumerate(self.radar):
            k = OFFSET + 4 * j
            pulse.visit(row[:, k : k + 4], self.clock)
        return row


def settle(name, seed, service=None, *, equip=Bench):
    rows = []

    class Experiment(dict(spindle=Spindle, loom=loom.Loom)[name]):
        def __init__(self, log, *args):
            super().__init__(log, *args)
            self.experiment = equip(log)

        def repair(self, codes, lo, hi, rate, close, flag):
            lab = self.experiment.act(codes)
            rows.append(lab)
            super().repair(codes, lo, hi, rate, close, flag, lab)

    book, tape, hands = loom.simulate(
        2,
        seed,
        exchange=Experiment,
        hand_stream=638 if name == "spindle" else 637,
        collider=service,
    )
    tape["lab"] = np.stack(rows)
    versions.audit(book, tape, hands)
    return book, tape, hands
