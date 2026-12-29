"""An adjacent generator on four homes, prepared by contact signs and native resets."""

from dataclasses import dataclass
from functools import cache
from random import Random

from flint import arb, ctx
import networkx as nx

from ..janus import network
from ..janus_exchange.law import settle_pages
from . import law, menu, odds, pair


ARMS = ("ordinary", "tied", "cut")
# The coordinate signs in the three native rectangles. The nonzero sizes
# are (U,V) on XZ, (V,U) on XY, (V,U) on YZ in that order.
PORTS = (
    (-1, 0, 1), (-1, 0, -1), (1, 0, 1), (1, 0, -1),
    (1, 1, 0), (-1, 1, 0), (1, -1, 0), (-1, -1, 0),
    (0, -1, -1), (0, 1, -1), (0, -1, 1), (0, 1, 1),
)


@cache
def paths(level):
    if level not in (0, 1):
        raise ValueError("Unsupported chart")
    near = network.levels()[level][0].across.tolist()
    graph = nx.from_dict_of_lists(dict(enumerate(near)))
    free = set(graph)
    result = []
    for i in sorted(graph):
        for j, distance in sorted(nx.single_source_shortest_path_length(graph, i, 3).items()):
            if distance == 3:
                for row in sorted(nx.all_shortest_paths(graph, i, j)):
                    if free.issuperset(row):
                        result.append(tuple(row[::-1] if level else row))
                        free.difference_update(row)
    return tuple(result)


def roots():
    g = 1/arb(5).sqrt()
    s = (1+g)/2
    return g, s.sqrt(), (1-s).sqrt()


def coordinates(p):
    _, u, v = roots()
    a, b, c = PORTS[p]
    if not b:
        return a*u, arb(0), c*v
    if not c:
        return a*v, b*u, arb(0)
    return arb(0), b*v, c*u


def probabilities():
    """Design weights for a native mixture. No evolution is performed here."""
    g, u, v = roots()
    s = u*u
    # In the two parity sectors cosh(2h)=3/2 and cosh(h)=sqrt(5)/2.
    norm = 3+arb(5).sqrt()
    a = arb(15).sqrt()/(2*norm)
    b = (arb(5).sqrt()/2+1)/norm
    d = (3-arb(5).sqrt())/norm
    e = (arb(5).sqrt()/2-1)/norm
    spread = (d-a*a).sqrt()
    first = (a-spread*v/u)/v
    second = (a+spread*u/v)/u
    return (s, (1+first)/2, (1+second)/2, (1+b/s**2)/2, (1-e/(1-s)**2)/2)


@cache
def cuts(bits):
    with ctx.workprec(bits+80):
        result = []
        for p in probabilities():
            if not 0 < p < 1:
                raise ArithmeticError("Unresolved mixture")
            x = p*(1 << bits)
            result.append((int(x.lower().floor().unique_fmpz()),
                           int(x.upper().ceil().unique_fmpz())))
        return result


def coin(seed, edge, label, index):
    rng = Random(f"Janus rectangle/{seed}/{edge}/{label}")
    value = bits = 0
    while True:
        value = (value << 64)+rng.getrandbits(64)
        bits += 64
        lo, hi = cuts(bits)[index]
        if value < lo:
            return 1
        if value >= hi:
            return -1


def interior(seed, edge, near, outer, inner, tied):
    # The middle contact supplies a shared rectangle. Only the tied
    # preparation also shares the sign ticket for its first coordinate.
    xy = coin(seed, edge, "rectangle", 0) > 0
    ticket = "first" if near or tied else "second"
    x = outer*coin(seed, edge, ticket, 1 if xy else 2)
    if not near:
        inner *= coin(seed, edge, "cross", 3 if xy else 4)
    return PORTS.index((x, inner, 0) if xy else (x, 0, outer*inner))


@dataclass(frozen=True)
class Probe(odds.SharpSwitch):
    role: str
    steps: int
    sign: int

    @property
    def outlets(self):
        q = {"X": 2, "Y": 4, "Z": 11}.get(self.role, 1)
        return odds.Label((q, 1)), odds.Label((q, -1))

    def vector(self):
        if self.role in ("X", "Y", "Z"):
            return [coordinates(i)["XYZ".index(self.role)] for i in menu.AXES]
        if self.steps not in (1, 2) or self.sign not in (-1, 1):
            raise ValueError("Expected one or two steps and a sign")
        g, _, _ = roots()
        # The two positive half angles use the native pentagon.
        c = (arb(5).sqrt()+(1 if self.steps == 1 else -1))/4
        z = (1-c*c).sqrt()
        a, b, d, e = c**3, arb(3).sqrt()*c*c*z, arb(3).sqrt()*c*z*z, z**3
        f = (d*d+e*e).sqrt()
        j = (b*b+f*f).sqrt()

        def contrast(i):
            x, y, w = coordinates(i)
            if self.role == "far":
                return (d*y+self.sign*e*w)/f
            if self.role == "near":
                return (b*x-self.sign*f*w)/j
            if self.role != "end":
                raise ValueError("Unknown station")
            # In the native ring, (u7-u5) is along n cross u1.
            axial = g*odds.real(menu.dot(i, 0))
            along = odds.real(menu.dot(i, 1))-axial
            across = odds.real(menu.dot(i, 7)-menu.dot(i, 5))/(2*arb.pi()/5).sin()/2
            return axial+a*along+self.sign*j*across

        return [contrast(i) for i in menu.AXES]


def settle(level, seed, order, arm):
    if arm not in ARMS or (not level and arm == "cut"):
        raise ValueError("Unknown preparation")
    role = {h: (i, row) for row in paths(level) for i, h in enumerate(row)}
    outside = {}
    middle = {}
    inputs = {}
    saved = {}

    def write(h, t, old, heard, neighbours):
        def ask(p, q, probe=None):
            request = law.JOINT if probe else (q, 1)
            slot, selected, draw = law.ticket(seed, h, t, request, probe)
            return law.service(level, h, neighbours[slot], p, selected, draw, probe)

        def post(sign):
            return ask(network.pole(0, sign), 0)

        if h not in role:
            return post(1)
        i, row = role[h]
        side = row[i ^ 1]
        inside = i in (1, 2)
        if t == 1:
            outside[h] = old.page.x*heard[side].page.x
        if t == 0 or (t == 1 and inside):
            peer = side if not t else row[3-i]
            edge = min(h, peer)
            rng = Random(f"Janus four/{seed}/{t}/{edge}")
            mask = 1 if rng.getrandbits(1) else -1
            reply, (raw, _) = pair.opening(level, seed+100000*t, h, (peer,), False,
                                           orientation=mask)
            bit = 1 if raw == 4 else -1
            if not t:
                inputs[h] = bit
            else:
                inputs[h] = interior(seed, edge, i == 1, inputs[h], bit, arm == "tied")
            return reply
        if t == 2:
            p = inputs.pop(h)
            if inside:
                middle[h] = old.page.x*heard[row[3-i]].page.x
                return ask(p, None, Probe("XYZ"[(seed//3) % 3], 0, 1))
            return post(p)
        if inside and t == 3:
            if i == 2 and level:
                saved[h, "tau"] = outside[h]*heard[side].page.x
            return post(outside[h]*heard[side].page.w)
        if i == 1 and t == 4:
            return post(outside[h])
        if not level or t < 3:
            return post(1)

        # Only the previous messages of direct neighbours can enter a probe.
        step = 1 if t < 7 else 2
        if i == 3 and t in (3, 7):
            return ask(network.pole(1, old.page.x), 0)

        if i == 2 and t in (4, 8):
            signed = outside[h]*heard[side].page.w
            saved[h, "lambda"] = signed
            return ask(network.pole(11, old.page.x), None,
                       Probe("far", step, 1 if arm == "cut" else signed))
        if i == 1 and t in (5, 9):
            return ask(network.pole(11, old.page.x), None,
                       Probe("near", step, middle[h]*heard[row[2]].page.w))
        if i == 0 and t in (6, 10):
            return ask(network.pole(7, old.page.x), None,
                       Probe("end", step, outside[h]*heard[side].page.w))
        # Reports reach the other reader after its decision is frozen.
        if i == 1 and t in (6, 10):
            saved[h, "sigma"] = heard[side].page.x
        if i == 1 and t in (7, 11):
            return post(saved.pop((h, "sigma"))*heard[side].page.w)
        if i == 2 and t in (6, 10):
            return post(saved.pop((h, "lambda")))
        if i == 2 and t in (7, 11):
            report = saved.pop((h, "tau"))
            if t == 7:
                saved[h, "tau"] = outside[h]*heard[side].page.x
            return post(report)
        return post(1)

    return settle_pages(level, order, write, law.relay)
