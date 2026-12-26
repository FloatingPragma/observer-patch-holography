"""An agreement clock on the ordinary private comparisons of Janus Balance."""

from dataclasses import dataclass
from functools import cache
from random import Random
from typing import NamedTuple

from flint import arb, ctx
import networkx as nx

from ..janus import network
from ..janus_exchange.law import settle_pages
from . import joint, law, menu, pair
from .exact import Q, word64


@cache
def preparation(code):
    """The native opening distribution, expressed on the six sharp questions."""
    if code not in (0, 4, 7):
        raise ValueError("Unknown hand")
    mean = [Q() for _ in menu.AXES]
    for mass, choices in ((1-joint.DOUBLE, tuple((i,) for i in menu.AXES)),
                          (joint.DOUBLE, joint.PAIRS)):
        for axes in choices:
            for bit in (1, -1):
                a, b = pair.directions(bit, axes, False)
                port = (1 if b == 1 else code) if code else a
                for j, i in enumerate(menu.AXES):
                    mean[j] += mass*menu.dot(port, i)/(2*len(choices))
    return tuple(mean)


def real(q):
    a, b, d = q.coefficients()
    return (a+arb(5).sqrt()*b)/d


def det(u, v, w):
    a, b, c = u[:3]
    d, e, f = v[:3]
    g, h, k = w[:3]
    return a*(e*k-f*h)-b*(d*k-f*g)+c*(d*h-e*g)


def projections(code, count, transverse=False):
    """Signed contrasts of the moved question in the oriented frame 0,1,4."""
    q = 5 if code else 0
    m = [real(x) for x in preparation(code)]
    r = (sum(x*x for x in m)/2).sqrt()
    n = [x/r for x in m]
    dot = [real(menu.dot(q, j)) for j in menu.AXES]
    gram = [[real(menu.dot(i, j)) for j in menu.AXES[:3]] for i in menu.AXES]
    volume = det(*gram[:3]).sqrt()
    angle = count*((1+r)/(1-r)).log()
    sine, cosine = angle.sin_cos()
    if transverse:
        axial = n[menu.AXES.index(q)]
        length = (1-axial*axial).sqrt()
        return tuple((cosine*det(dot, n, row)/volume+sine*(u-axial*v))/length
                     for u, v, row in zip(dot, n, gram, strict=True))
    radial = n[menu.AXES.index(q)]*(1-cosine)
    return tuple(cosine*u+radial*v+sine*det(n, dot, row)/volume
                 for u, v, row in zip(dot, n, gram, strict=True))


def thresholds(code, count, bits, transverse=False):
    return boundaries(Dial(code, count, transverse), bits)


@cache
def boundaries(question, bits):
    """Enclose axis and conditional cuts. A ticket is accepted only off the cuts."""
    scale = 1 << bits
    with ctx.workprec(bits+80):
        def bound(x):
            y = x*scale
            return (int(y.lower().floor().unique_fmpz()),
                    int(y.upper().ceil().unique_fmpz()))

        vector = question.vector()
        if not sum(x*x for x in vector).contains(2):
            raise ArithmeticError("Unit response lost")
        currents = [x/real(menu.H) for x in vector]
        spare = (1-sum(map(abs, currents)))/6
        mass = [abs(x)+spare for x in currents]
        if not all(w > 0 for w in mass):
            # The supported nonzero turns have positive mass on every axis.
            raise ArithmeticError("Unresolved axis support")
        axis = tuple(bound(sum(mass[:j])) for j in range(1, 6))
        slots = tuple((bound((1+x/w)/2), bound((1-x/w)/2))
                      for x, w in zip(currents, mass))
        return axis, slots


def select(code, count, words, slot=None, *, transverse=False):
    return pick(Dial(code, count, transverse), words, slot)


def pick(question, words, slot=None):
    value = bits = 0
    for word in words:
        value = (value << 64)+word64(word)
        bits += 64
        axis, sides = boundaries(question, bits)
        cuts = axis if slot is None else (sides[slot[0]][slot[1]],)
        for i, (low, high) in enumerate(cuts):
            if value < low:
                return i
            if value < high:
                break
        else:
            return len(cuts)
    raise ValueError("Need a longer ticket")


class Label(NamedTuple):
    tag: tuple[int, int]


class SharpSwitch:
    """Choose both alternatives from the six projections before reading a side."""

    def draw(self, words):
        axis = pick(self, words)
        sign = 1 if word64(next(words)) & 1 else -1
        plus = pick(self, words, (axis, 0))
        minus = pick(self, words, (axis, 1))
        return axis, sign, plus, minus


@dataclass(frozen=True)
class Dial(SharpSwitch):
    code: int
    count: int
    transverse: bool = False

    @property
    def outlets(self):
        q = 5 if self.code else 0
        return Label((q, 1)), Label((q, -1))

    def vector(self):
        return projections(self.code, self.count, self.transverse)


@cache
def partners(level):
    """Supply disjoint direct contacts, with a unique tie break on the two charts."""
    graph = nx.Graph()
    for i, row in enumerate(network.levels()[level][0].across.tolist()):
        for j in row:
            if i < j:
                graph.add_edge(i, j, weight=1 << graph.number_of_edges())
    edges = nx.max_weight_matching(graph, maxcardinality=True)
    links = {a: b for edge in edges for a, b in (edge, tuple(reversed(edge)))}
    return tuple(links[i] for i in range(len(graph)))


def settle(level, seed, order, *, transverse=False, reverse=False):
    if level != 1 and (transverse or reverse):
        raise ValueError("No advances on this chart")
    links = partners(level)
    pending = {}
    hands = {}
    steps = {}
    color = {}
    sense = {}

    def write(h, t, old, heard, neighbours):
        if not t:
            reply, (a, b) = pair.opening(level, seed, h, neighbours, False)
            color[h] = 7 if reply.page.x > 0 else 4
            pending[h] = a, (1 if b == 1 else color[h])
            return reply

        def ask(p, request, table=None):
            slot, selected, draw = law.ticket(seed, h, t, request, table)
            return law.service(level, h, neighbours[slot], p, selected, draw, table)

        if t == 1:
            turn = joint.TURNS[old.page.q]
            rng = Random(f"Janus test axis/{seed}/{h}")
            k = rng.choice((4, 5))
            reply = ask(rng.randrange(12), (turn[k], 1))
            d = sense[h] = -reply.page.w
            hands[h] = [network.pole(p, d) for p in pending.pop(h)]
            steps[h] = 0
            return reply

        side = t % 2
        if t < 6:
            reply = ask(hands[h][side], ((4, 1, 0, 5)[t-2], 1))
        else:
            if not side and old.page.x != heard[links[h]].page.x:
                steps[h] += 1
            q = 5 if side else 0
            code = color[h] if side else 0
            moved = transverse and t >= 10
            k = sense[h]*steps[h]*(-1 if reverse and side else 1)
            table = Dial(code, k, moved) if k or moved else menu.sharp(q)
            reply = ask(hands[h][side], law.JOINT, table)
        hands[h][side] = network.pole(reply.page.q, reply.page.w)
        return reply

    return settle_pages(level, order, write, law.relay)
