"""An autonomous strip reader travels with the same service as the probes."""

from dataclasses import dataclass
from collections import Counter
import numpy as np


def longest(graph):
    paths = {0: [0]}
    todo = [0]
    for k in todo:
        for j in sorted(graph[k]):
            if j not in paths:
                paths[j] = paths[k] + [j]
                todo.append(j)
    return paths[todo[-1]]


LEFT, SOURCE, RIGHT = 0, 6, 23
# strip length, incident pieces, location of mirror
SETTINGS = (
    (2, 2, 18),
    (3, 6, 22),
    (4, 4, 18),
    (6, 3, 16),
    (6, 6, 15),
    (2, 1, 18),
    (3, 0, 18),
)
# local displays are only disclosed on marked arrivals
(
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
    _RESERVED,
    ACCEPT,
    _SPARE,
    ARRIVE,
    REJECT,
    RISING,
) = range(25)
FLASH = 25
(
    TO_SOURCE,
    TO_MIRROR,
    SOURCE_BACK,
    MIRROR_BACK,
    FAR_SOURCE,
    FAR_MIRROR,
    SOURCE_OTHER,
    MIRROR_OTHER,
) = range(40, 48)
WIDTH = 48


def need(test, why):
    if not test:
        raise ArithmeticError(why)


class Store:
    def __init__(self):
        self.items = 0

    def issue(self, n):
        out = list(range(self.items, self.items + n))
        self.items += n
        return out


class Body:
    def __init__(self, r, store):
        self.a = store.issue(r)
        self.b = store.issue(r)
        self.area = [list(range(j * r, (j + 1) * r)) for j in range(r)]
        self.side = 1
        self.slot = 0
        self.beats = 0

    def hit(self, incoming):
        need(self.side == 1 and not self.slot, "off phase")
        flat = [x for row in self.area for x in row]
        rowlen = len(self.a) + len(incoming)
        rows = [flat[k : k + rowlen] for k in range(0, len(flat), rowlen)]
        if len(rows[-1]) != rowlen:
            return False, incoming
        self.a.extend(incoming)
        self.area = rows
        excess = self.b[len(rows) :]
        del self.b[len(rows) :]
        return True, excess

    def mirror(self, bank):
        need(not self.slot and self.side == 1, "mirror phase")
        selected = self.a[len(self.b) :]
        need(len(selected) <= len(bank), "supply")
        self.a = self.a[: len(self.b)] + bank[: len(selected)]
        del bank[: len(selected)]
        return selected

    def cross(self):
        self.slot += 1
        if self.slot == len(self.a if self.side > 0 else self.b):
            self.slot = 0
            self.side *= -1
            if self.side > 0:
                self.beats += 1
                return True
        return False


@dataclass
class Flight:
    x: int
    dst: int
    key: int
    pieces: object = 1

    def land(self):
        if self.x != self.dst:
            self.x += 1 if self.x < self.dst else -1
        return self.x == self.dst


class Machine:
    def __init__(self, info, setting, *, radar=True):
        self.radar = radar
        self.line = longest(info["neighbors"])
        need(len(self.line) == 24, "path")
        self.home = info["initial_loads"]
        self.gain = {x: 1 + int(self.home[self.line[x]]) for x in [LEFT, RIGHT]}
        r, f, self.mirror = setting
        self.store = Store()
        self.body = Body(r, self.store)
        self.beam = self.store.issue(f)
        self.bank = self.store.issue(16)
        self.received = []
        self.startarea = Counter(range(r * r))
        self.direction = 1
        self.stage = "open"
        self.x = SOURCE
        self.index = 0
        self.people = len(info["faces"])
        self.signals = []
        self.watches = {}
        self.display = {}
        self.held = []
        self.calibrated = set()

    def flash(self):
        need(self.index < TO_SOURCE - FLASH, "overflow")
        for dst in (LEFT, RIGHT):
            self.signals.append(Flight(self.x, dst, FLASH + self.index))
        self.index += 1

    def verify(self):
        items = self.bank + self.beam + self.received
        if self.body:
            items += self.body.a + self.body.b
            need(
                Counter(x for row in self.body.area for x in row) == self.startarea,
                "comparison",
            )
            need(
                len(self.body.area) == len(self.body.b)
                and all(len(row) == len(self.body.a) for row in self.body.area),
                "shape",
            )
        else:
            need(
                Counter(x for row in self.retired for x in row) == self.startarea,
                "missing comparison",
            )
        for f in self.signals:
            if isinstance(f.pieces, list):
                items += f.pieces
        need(sorted(items) == list(range(self.store.items)), "missing piece")

    def capture(self, out):
        for dst, k, p in ((LEFT, OUT_A, self.body.a), (RIGHT, OUT_B, self.body.b)):
            self.signals.append(Flight(self.x, dst, k, p))
        out[self.x, ARRIVE] = self.body.beats
        self.retired = self.body.area
        self.body = None
        self.stage = "done"

    def impact(self, out):
        out[self.x, WORK] = len(self.beam)
        ok, refund = self.body.hit(self.beam)
        out[self.x, ACCEPT if ok else REJECT] = 1
        self.beam = []
        self.signals.append(Flight(self.x, LEFT, REFUND, refund))
        self.stage = "out"
        if not ok or len(self.body.a) == len(self.body.b):
            self.capture(out)

    def advance(self, out):
        if self.stage == "done":
            return
        if self.stage == "open":
            self.flash()
            self.stage = "rest"
            return
        before = self.x
        self.x += self.direction * self.body.side
        need(LEFT <= self.x <= RIGHT, "outside")
        out[before, POS if self.x > before else NEG] = 1
        if not self.body.cross():
            return
        self.flash()
        out[self.x, TURN] = self.body.beats
        if self.stage == "rest":
            if self.body.beats == 2:
                self.impact(out)
        elif self.stage == "out" and self.x == self.mirror:
            self.stage = "in"
            self.direction = -1
            old = len(self.bank)
            burst = self.body.mirror(self.bank)
            out[self.x, BANK_IN] = old - len(self.bank)
            self.signals.append(Flight(self.x, RIGHT, BANK_OUT, burst))
        elif self.stage == "in" and self.x == SOURCE:
            self.capture(out)

    def read(self, out, h):
        out[h, MARK] = self.display[h]

    def visit(self):
        full = np.zeros((self.people, WIDTH), dtype="<i4")
        out = np.zeros((len(self.line), WIDTH), dtype="<i4")
        if self.stage == "open":
            # A local watch is successive returns off the neighbouring home.
            for x, y in [(LEFT, LEFT + 1), (RIGHT, RIGHT - 1)]:
                self.watches[x] = Flight(x, y, 0)
                self.display[x] = 20 + self.line[x]
            self.read(out, LEFT)
            self.read(out, RIGHT)
            out[LEFT, SENT] = out[RIGHT, SECOND] = 1
            self.signals = [Flight(LEFT, RIGHT, PING), Flight(RIGHT, LEFT, LATER)]
            if self.radar:
                self.signals += [
                    Flight(LEFT, SOURCE, TO_SOURCE),
                    Flight(LEFT, self.mirror, TO_MIRROR),
                    Flight(RIGHT, SOURCE, FAR_SOURCE),
                    Flight(RIGHT, self.mirror, FAR_MIRROR),
                ]
            out[SOURCE, FIRE] = 1
        else:
            for x, w in self.watches.items():
                if w.land():
                    if w.dst == x:
                        self.display[x] += self.gain[x]
                        if x not in self.calibrated:
                            self.calibrated.add(x)
                            out[x, RISING] = 1
                            self.read(out, x)
                        w.dst = LEFT + 1 if x == LEFT else RIGHT - 1
                    else:
                        w.dst = x
            active = self.signals
            self.signals = []
            held, self.held = self.held, []
            for w in held:
                if w.pieces == 2:
                    w.pieces = 1
                    self.held.append(w)
                else:
                    out[w.x, AGAIN] = 1
                    self.read(out, w.x)
                    self.signals.append(w)
            for w in active:
                if not w.land():
                    self.signals.append(w)
                    continue
                need(out[w.x, w.key] == 0, "collision")
                if w.key in (TO_SOURCE, TO_MIRROR, FAR_SOURCE, FAR_MIRROR):
                    target = LEFT if w.key in (TO_SOURCE, TO_MIRROR) else RIGHT
                    self.signals.append(Flight(w.x, target, w.key + 2))
                    out[w.x, w.key] = 1
                    continue
                self.read(out, w.x)
                if isinstance(w.pieces, list):
                    self.received += w.pieces
                    out[w.x, w.key] = len(w.pieces)
                else:
                    out[w.x, w.key] = 1
                if w.key == PING:
                    self.signals.append(Flight(RIGHT, LEFT, ECHO))
                    out[RIGHT, REPLY] = 1
                if w.key == LATER:
                    self.held.append(Flight(LEFT, RIGHT, LAST, 2))
        self.advance(out)
        self.verify()
        full[self.line] = out
        return full if self.radar else full[:, :TO_SOURCE].copy()
