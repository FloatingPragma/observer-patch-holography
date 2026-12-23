"""Causal implementation of Hinge's issued signed checks on a five-cell patch.

The command order and seed are inputs. No global expectation register or
precomputed reply table is used. Cell indices are Screen(0) indices.
"""

from itertools import product
from random import Random
from typing import NamedTuple

from . import memory


PATCH = (0, 1, 2, 3, 5)
HUBS = (0, 1)
# Each helper has one active link to a hub. X, Y, Z follow the local slots.
LINKS = {
    frozenset(e): q
    for e, q in [
        ((0, 1), "XZIII"),
        ((0, 2), "ZIXII"),
        ((1, 3), "IXIZI"),
        ((0, 5), "YIIIZ"),
    ]
}


class Request(NamedTuple):
    sender: int
    other: int
    axis: str
    reset: bool = False

    def query(self):
        link = LINKS[frozenset((self.sender, self.other))]
        if self.axis == "*":
            return link
        letters = ["I"] * len(PATCH)
        letters[PATCH.index(self.sender)] = self.axis
        return "".join(letters)


def block(t):
    """The supplied 56 trials of block t in the signed reference."""
    programs = {
        "T": "0Z 1Y 01 1X 1Y 01",
        "U": "0Y 1Y 3Y 13 3X 01",
        "D": "0Y 1Y 2Y 02 2Z 3Y 13 3X 01",
        "F": "0Y 1Y 2Y 02 2Z 3Y 13 3X 01 5Y 05",
    }
    pairs = [(kind, a + b) for kind, a, b in product("TUD", "XYZ", "XYZ")] + [
        ("F", "YZ")
    ]
    for kind, pair in pairs:
        for order in (1, -1):
            right = 5 if kind == "F" else 1
            tail = ["0" + pair[0], str(right) + pair[1]][::order]
            sequence = programs[kind].split() + tail
            if kind == "D" and t % 2:
                tag = sequence.pop(7)
                late = t % 4 == 3 and tail[0] in ("0X", "1Z")
                sequence.insert(8 + int(late), tag)
            for j, (h, axis) in enumerate(sequence):
                h = int(h)
                if axis.isdigit():
                    yield Request(h, int(axis), "*", j == 0)
                else:
                    k = {0: 1, 1: 0, 2: 0, 3: 1, 5: 0}[h]
                    if h == 0 and kind == "F" and j >= len(sequence) - 2:
                        k = 5
                    yield Request(h, k, axis, j == 0)


class Book:
    """One endpoint's state. The second copy is updated only at a shared post."""

    def __init__(self, seed):
        self.coin = Random(seed)
        self.state = memory.blank(len(PATCH))
        self.done = 0
        self.pending = None

    def record(self, request, port, received=None):
        # The request identifies the scheduled actors. The axis is on the page.
        cmd = request._replace(axis="XYZ*"[port])
        if cmd.reset:
            self.state = memory.blank(len(PATCH))
        q = cmd.query()
        p = memory.chance(self.state, q)
        # Synchronized pseudorandom streams reproduce the published seeded trace.
        # A recipient accepts only the posted reply, checking it against the seed.
        draw = self.coin.randrange(p.denominator) if p.denominator > 1 else 0
        sign = 1 if draw < p.numerator else -1
        if received is not None and received != sign:
            raise ValueError("Posted reply disagrees with local prediction")
        self.state = memory.check(self.state, q, sign)
        self.done += 1
        return sign


class Service:
    """Two endpoint books and their one-hop requests. Each attempt is one paired post."""

    def __init__(self, requests, seed, wave=None):
        self.requests = tuple(requests)
        self.books = [Book(seed), Book(seed)]
        self.journals = {i: [] for i in PATCH}
        self.wave = wave

    def ready(self, h):
        """The post-wave cut is a local guard, never a poll of distant cells."""
        wave = self.wave
        return wave is None or (
            wave.released(h)
            and wave.sent[h] == wave.horizon
            and all(len(lane.arrivals) == wave.horizon for lane in wave.inbox[h])
        )

    def attempt(self, edge, choose=None):
        i, j = sorted(edge)
        if i not in HUBS or frozenset(edge) not in LINKS:
            raise ValueError("Ineligible contact")
        if not (self.ready(i) and self.ready(j)):
            return None
        a = self.books[i]
        if j == 1 and any(b.pending is not None for b in self.books):
            source = 0 if a.pending is not None else 1
            sender, receiver = self.books[source], self.books[1 - source]
            port, sign = sender.pending
            receiver.record(self.requests[receiver.done], port, sign)
            sender.pending = None
            page = (source, 1 - source, port + 4, sign)
        else:
            if a.pending is not None or a.done == len(self.requests):
                return None
            request = self.requests[a.done]
            if frozenset((request.sender, request.other)) != frozenset(edge):
                return None
            axis = request.axis
            if choose is not None and axis != "*":
                axis = choose(request.sender, tuple(self.journals[request.sender]))
                if axis not in ("X", "Y", "Z"):
                    raise ValueError("A late sharp setting must be a local axis")
            port = "XYZ*".index(axis)
            sign = a.record(request, port)
            if j == 1:
                self.books[j].record(request, port, sign)
            else:
                a.pending = (port, sign)
            page = (request.sender, request.other, port, sign)
        self.journals[i].append(page)
        self.journals[j].append(page)
        return page

    def run(self, order=tuple(LINKS), choose=None):
        """An exhaustive repeated sweep of the four links, with no global routing."""
        if set(order) != set(LINKS):
            raise ValueError("Every service link must be visited")
        while True:
            changed = False
            for edge in order:
                page = self.attempt(edge, choose)
                if page is not None:
                    changed = True
                    yield page
            if not changed:
                if any(
                    b.pending is not None or b.done != len(self.requests)
                    for b in self.books
                ):
                    raise RuntimeError(
                        "Signed contact blocked. Continue delivery of the free packets."
                    )
                return


def trailing_window(width):
    """Header suffixes identify the physical operation and trial reset on this menu.

    Every trial has at least eight contacts. Any window of width at most
    eight spans at most one earlier trial.
    """
    if not 1 <= width <= 8:
        raise ValueError("Unsupported window")
    trials = set()
    for t in range(4):
        trial = ()
        for cmd in block(t):
            if cmd.reset and trial:
                trials.add(trial)
                trial = ()
            trial += (cmd,)
        trials.add(trial)

    def header(cmd):
        i, j = cmd.sender, cmd.other
        p = "XYZ*".index(cmd.axis)
        return (i, p) if max(i, j) == 1 else (min(i, j), p + 4)

    assert len(trials) == 80 and min(map(len, trials)) >= 8
    starts = {tuple(map(header, trial))[-width:] for trial in trials} | {()}
    table = {}
    for past, trial in product(starts, trials):
        for cmd in trial:
            past = (past + (header(cmd),))[-width:]
            if table.setdefault(past, cmd) != cmd:
                raise ValueError("Ambiguous header window")
    return table


def decode(journal):
    """One hub reads the issued commands from its own signed posts."""
    table = trailing_window(4)
    prefix = ()
    for i, j, port, sign in journal:
        if max(i, j) != 1:
            continue
        prefix = (prefix + ((i, port),))[-4:]
        yield table[prefix], sign
