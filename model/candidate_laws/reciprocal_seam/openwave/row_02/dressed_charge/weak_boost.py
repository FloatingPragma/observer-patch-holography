"""An inner-star false positive and a finite fixed-inventory test of boost moments."""

from collections import deque
from dataclasses import dataclass
from functools import cache
import json

import sympy as sp

from ..enclosure.transport.transfer.boost import measure as b

star = b.star
READ = tuple(b.pilot.FACES)
PROBES = (8, 22, 23, 25, 28, 50)
# The outer reader is the fourth cut. Inner weights multiply the corresponding
# electric squares. This deliberately chosen profile defeats four delay tests.
WEIGHTS = {
    (913, 924): sp.Rational(3258701, 146),
    (916, 919): sp.Rational(21, 2),
    (916, 948): sp.Rational(3535863, 146),
    (918, 924): sp.Rational(2443971, 73),
}


@dataclass
class Setup:
    origin: dict
    clock: dict
    links: list
    start: dict
    low: sp.Matrix
    cut: sp.Matrix
    c: sp.Matrix
    inverse: sp.Matrix


@cache
def setup():
    origin, clock, _, cut, local, _ = b.chart()
    data = [json.loads(p.read_bytes()) for p in (star.leak.halo.PARENT, star.leak.halo.HALO)]
    edges, _, c, area, _ = b.topology.topology(
        {k: data[0][k]+data[1][k] for k in ("faces", "missing")})
    links, owners, d, _, _ = star.chart()
    low = d.T*sp.Matrix([-int(i in star.MAIN) for i in owners])
    start = {i: 5 if i in star.MAIN else 1 if i in dict(star.WORD)
             else 4 if i in star.UPPERS else 0 for i in owners}
    index = [edges.index(e) for e in links]
    if c[:, READ] != local or any(c.T*cut*sp.ones(6, 1)):
        raise ArithmeticError("Mismatched geometry or static write")
    # Keep physical bookings on the inner chart. Field propagation uses all rims.
    if any(v for i in set(range(c.rows))-set(index) for v in c[i, :61]):
        raise ArithmeticError("Unavailable probe contact")
    # No path of three face adjacencies from the sources can leave and return.
    full = {j for j in range(c.cols) if all(sum(map(abs, c[i, :])) == 2
            for i in range(c.rows) if c[i, j])}
    gram = c.T*c
    support = set(PROBES) | {i for i, a in enumerate(c.T*cut[:, 3]) if a}
    if not support <= full or any(gram[i, j] and j not in full
                                  for i in support for j in range(c.cols)):
        raise ArithmeticError("Wider geometry needed")
    # Reorder electric coordinates so the booked contacts come first.
    order = index+sorted(set(range(c.rows))-set(index))
    return Setup(origin, clock, links, start, low, cut[order, :], c[order, :], area.inv())


def circuit(u, face):
    """Bring a colour along vacancies, turn once, restore every tag."""
    rim = {e[::int(v)]: i for i, e in enumerate(u.links) if (v := u.c[i, face])}
    vertices = {a for a, _ in rim}
    if len(vertices) != len(rim) or any(u.start[a] for a in vertices):
        raise ArithmeticError("The chosen probes need a simple vacant rim")
    queue = deque((a, ()) for a, _ in star.WORD)
    seen = set()
    while queue:
        a, path = queue.popleft()
        if a in vertices:
            break
        for i, e in enumerate(u.links):
            if a in e:
                j = sum(e)-a
                if not u.start[j] and j not in seen:
                    seen.add(j)
                    queue.append((j, path+(i,)))
    else:
        raise ArithmeticError("No vacant path to the rim")
    first = a
    turn = []
    while rim:
        # A positive colour moving backwards writes +1 in rim orientation.
        edge, = [e for e in rim if e[1] == a]
        turn.append(rim.pop(edge))
        a = edge[0]
    if a != first:
        raise ArithmeticError("Open circuit")
    return path+tuple(turn+turn[-2:0:-1])+path[::-1]


def verify_circuit(u, face):
    word = circuit(u, face)
    target = u.c[:len(u.links), face]
    for sign, route in ((1, word), (-1, word[::-1])):
        shift, end, tags = star.source.stroke(u.start, u.links, route)
        if (shift != sign*target or end != u.start or any(k != v for k, v in tags.items())
                or any(x in star.MAIN for i in route for x in u.links[i])):
            raise ArithmeticError("Stock, orientation or lower changed")
    return [u.links[i] for i in word]


def advance(u, e, flux, step):
    flux = flux-step*u.c.T*e
    return e+step*u.c*u.inverse*flux, flux


def records(u, step=b.H):
    """Odd means for opposite signed circuits, indexed by time then source."""
    e = u.c[:, PROBES]
    flux = sp.zeros(u.c.cols, len(PROBES))
    rows = []
    for n in range(4):
        volt = u.cut.T*e
        if any(sp.ones(1, 6)*volt):
            raise ArithmeticError("Common charge changed")
        rows.append(volt[:5, :].col_join(flux[READ, :]).T)
        if n < 3:
            e, flux = advance(u, e, flux, step)
    return rows


def delays(u, step=b.H):
    """Native temporary fourth swap. One measured column suffices by reciprocity."""
    first = u.cut[:, 3]
    reader = first.copy()
    for edge, weight in WEIGHTS.items():
        i = u.links.index(edge)
        reader[i] += 2*u.low[i]*weight
    e, flux = first, sp.zeros(u.c.cols, 1)
    result = []
    for n in range(1, 5):
        e, flux = advance(u, e, flux, step)
        if n == 1:
            e -= first
        result.append(-reader.dot(e)/(b.KAPPA*n*step**2))
    return result


def second(rows):
    return sp.Matrix.vstack(*(rows[i+2]-2*rows[i+1]+rows[i] for i in (0, 1)))


def two_counts(u):
    """How many active directions can *all* early inner-face tests cover?"""
    faces = [j for j in range(61) if all(not u.c[i, j]
             for i, e in enumerate(u.links) if set(e) & set(star.MAIN))]
    gram = u.c.T*u.c
    d = u.inverse*gram
    electric = -b.H**2*(u.cut.T*u.c)[:5, :]*d*(sp.eye(u.c.cols)-b.H**2*d)
    magnetic = b.H**3*gram[READ, :]*d
    table = electric.col_join(magnetic)[:, faces].T
    blind = sp.Matrix([-54, 102, -30, 0, 12, 0, 4, 22, 9, 4, 118])
    if table.rank() != 10 or any(table*blind):
        raise ArithmeticError("Unexpected early resolution")
    return len(faces)


def strings(m):
    return [[str(v) for v in row] for row in m.tolist()]


def run():
    u = setup()
    paths = {str(f): verify_circuit(u, f) for f in PROBES}
    rates = delays(u)
    if rates != [sp.Rational(u.clock["gap"])]*4 or delays(u, sp.Rational(1, 4)) != rates:
        raise ArithmeticError("Signed delay control failed")
    rows = records(u)
    m = second(rows)
    gram = m.T*m-sp.eye(11)/425**2
    if not all(gram[:i, :i].det() > 0 for i in range(1, 12)):
        raise ArithmeticError("Unresolved profile")
    changed = second(records(u, sp.Rational(1, 4)))
    return dict(source=u.origin, clock=u.clock, circuits=paths, contacts=star.WORD,
                faces=READ, delays=list(map(str, rates)),
                panel=[strings(z) for z in rows], early=two_counts(u),
                fitted=strings(m[:, 3]/18), changed=strings(changed[:, 3]/18))


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
