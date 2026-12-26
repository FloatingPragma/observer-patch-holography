"""Join two neighbouring private choices using only delivered masked answers."""

from functools import cache
from random import Random

from flint import arb, ctx
import networkx as nx

from ..janus import network
from ..janus_exchange.law import settle_pages
from . import four, law, pair


SETTINGS = ("XXX", "YXX", "XYY", "ZZY", "YZZ")


@cache
def paths():
    graph = nx.from_dict_of_lists(dict(enumerate(network.levels()[1][0].across.tolist())))
    free = set(graph)
    result = []
    for i in sorted(graph):
        for j, distance in sorted(nx.single_source_shortest_path_length(graph, i, 4).items()):
            if distance == 4:
                for row in sorted(nx.all_shortest_paths(graph, i, j)):
                    if free.issuperset(row):
                        result.append(tuple(row))
                        free.difference_update(row)
    return tuple(result)


def tables():
    """Each row contains (probability, label) pairs. The labels after flags are ports."""
    g, u, v = four.roots()
    s = u*u
    b = (arb(3).sqrt()*g.atanh()).tanh()/arb(3).sqrt()
    a, e, d = (g+b)/2, (g-b)/2, g*b
    gap = (u-a)/s
    x = u-gap
    p = s*s-(e/gap)**2
    q = s-p
    t = (b*u-d)/(gap*p*u)
    y = (d-b*x)/(gap*q*u)
    z = e/(q*u*v)

    def complete(*entries):
        spare = (1-sum(w for w, _ in entries))/arb(2)
        return (*entries, (spare, 0), (spare, 3))

    # Side 0 uses XY and side 1 uses XZ. The middle may also use YZ.
    r, l = t/u, t*(1-v/u)/u
    m, n = z/u, (y-v*z/u)/u
    return {
        "flags": ((p, 0), (q, 1), (q, 2), (1-p-2*q, 3)),
        "side0": (((1+x/v)/2, 4), ((1-x/v)/2, 5)),
        "side1": ((arb(1), 2),),
        "centre0": complete((r, 4), (l/2, 2), (l/2, 3)),
        "centre1": complete(((y/u-z/v)/2, 2), ((y/u+z/v)/2, 3)),
        "centre2": complete((m, 11), (n/2, 4), (n/2, 5)),
        "centre3": complete(),
    }


@cache
def cuts(bits):
    with ctx.workprec(bits+80):
        result = {}
        for name, entries in tables().items():
            total = arb(0)
            bounds = []
            for probability, label in entries:
                if not probability > 0:
                    raise ArithmeticError("Unresolved branch")
                total += probability
                scaled = total*(1 << bits)
                bounds.append((int(scaled.lower().floor().unique_fmpz()),
                               int(scaled.upper().ceil().unique_fmpz()), label))
            if not total.contains(1):
                raise ArithmeticError("Unbalanced probabilities")
            result[name] = bounds
        return result


def choose(seed, home, name):
    rng = Random(f"Janus five/{seed}/{home}/{name}")
    bits = value = 0
    while True:
        value = (value << 64)+rng.getrandbits(64)
        bits += 64
        for low, high, label in cuts(bits)[name]:
            if value < low:
                return label
            if value < high:
                break


def turn(port, a, b):
    x, y, z = four.PORTS[port]
    return four.PORTS.index((a*x, b*y, a*b*z))


def scores(setting, left, right, central, m, n, outside, far):
    if setting == "XXX":
        return outside*left, right*far, outside*left*right*far
    if setting == "YXX":
        return m*left*central, m*left*central*right*far
    if setting == "XYY":
        return n*central*right, outside*left*n*central*right
    if setting == "ZZY":
        return (outside*m*n*left*central*right,)
    if setting == "YZZ":
        return (-m*n*left*central*right*far,)
    raise ValueError("Unknown reading")


def settle(seed, order, setting, cut):
    if setting not in SETTINGS:
        raise ValueError("Unsupported setting")
    roles = {h: (i, row) for row in paths() for i, h in enumerate(row)}
    memory = {h: {} for h in roles}

    def write(h, j, old, heard, neighbours):
        def ask(port, probe=None):
            request = law.JOINT if probe else (0, 1)
            slot, selected, draw = law.ticket(seed, h, j, request, probe)
            return law.service(1, h, neighbours[slot], port, selected, draw, probe)

        def post(value):
            return ask(network.pole(0, value))

        if h not in roles:
            return post(1)
        i, row = roles[h]
        book = memory[h]

        def open_with(k):
            peer = row[k]
            rng = Random(f"Janus five opening/{seed}/{j}/{min(h, peer)}")
            mask = 2*rng.getrandbits(1)-1
            reply, (raw, _) = pair.opening(1, seed+100000*j, h, (peer,), False,
                                           orientation=mask)
            book[j] = 1 if raw == 4 else -1
            return reply

        def parity(k):
            return old.page.x*heard[row[k]].page.x

        if i in (0, 4):
            if j == 0:
                return open_with(1 if i == 0 else 3)
            return post(book[0] if j == 7 else 1)

        if i in (1, 3):
            end, step = (0, 1) if i == 1 else (4, 2)
            if j == 0:
                return open_with(end)
            if j == 1:
                book["outer"] = parity(end)
            if j in (step, step+2):
                return open_with(2)
            if j == step+3:
                book["pad"] = parity(2)*book[step+2]
            if j == step+5:
                flag = heard[row[2]].page.w * (1 if cut else book["pad"])
                book["flag"] = int(flag < 0)
            if j == 7:
                port = choose(seed, h, f"side{book['flag']}")
                return ask(turn(port, book[0], book[step]), four.Probe(setting[i-1], 0, 1))
            if j == 8:
                return post(book["outer"]*heard[row[end]].page.w)
            return post(1)

        if j in (2, 3):
            book[j-1, "parity"] = parity(1 if j == 2 else 3)
        if j in (1, 2, 3, 4):
            return open_with(1 if j % 2 else 3)
        if j == 5:
            book["pair"] = choose(seed, h, "flags")
        if j in (5, 6):
            bit = (book["pair"] >> (6-j)) & 1
            return post((1-2*bit)*book[j-2])
        if j == 7:
            port = choose(seed, h, f"centre{book['pair']}")
            return ask(turn(port, book[1], book[2]), four.Probe(setting[1], 0, 1))
        if j == 8:
            book["responses"] = heard[row[1]].page.w, heard[row[3]].page.w, old.page.w
        if j == 9:
            book["scores"] = scores(setting, *book["responses"],
                                    book[1, "parity"], book[2, "parity"],
                                    heard[row[1]].page.w, heard[row[3]].page.w)
        if j >= 9 and j-9 < len(book["scores"]):
            return post(book["scores"][j-9])
        return post(1)

    return settle_pages(1, order, write, law.relay)
