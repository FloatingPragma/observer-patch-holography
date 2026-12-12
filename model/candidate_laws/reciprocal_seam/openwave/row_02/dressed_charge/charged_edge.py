"""An integer electric preparation with a small *positive* first charging energy."""

from collections import Counter
from fractions import Fraction as F
from functools import cache
import json
from operator import index

import numpy as np

from . import native_arm as source

U, L = source.U, source.L
STORE = (2682, 2685)


def layout(m):
    if not 1 <= index(m) <= 16:
        raise ValueError("The four-link cells must fit the registered path")
    path, sides = source.source()
    n = 4*m
    path = path[:n+1]
    sides = sides[:n+1]
    # The entrance also has a two-seat storage arm.
    edges = source.fixed.links(path, sides)+((path[0], STORE[0]), STORE)
    w = source.fixed.archive()
    sites = {path[0]}
    for a, b in edges:
        if a not in sites or b in sites or b not in w["peers"][a, w["enrolled"][a]]:
            raise ValueError("Not an enrolled tree")
        sites.add(b)
    return path, sides, edges


def plan(m):
    p, b, edges = layout(m)
    stock = {j: U for _, j in edges}
    stock.update(dict.fromkeys(p, 0))
    stock[p[1]], stock[p[2]] = 6, U
    stock[STORE[0]], stock[STORE[1]] = 0, L
    stock[b[-1][0]], stock[b[-1][1]] = 0, 0
    stock[b[2][0]], stock[b[2][1]], stock[b[-2][0]] = 1, 2, L
    moves = [(p[1], b[-1][0]), (p[2], b[-1][1]), STORE,
             (b[2][0], b[1][0]), (b[2][1], b[1][1]), (b[-2][0], b[2][0])]
    for k in range(3, 4*m-1, 4):
        for colour, (a, y) in enumerate(((b[k+2][0], b[k][0]), (b[k+3][0], b[k+1][0]),
                                         (b[k+3][1], b[k+1][1])), 1):
            stock[a] = colour
            moves.append((a, y))
    if [(i, j) for i, j in edges if {stock[i], stock[j]} == {0, 6}] != [p[:2]]:
        raise ValueError("Ambiguous strict entrance")
    routes = {p[0]: (p[0],)}
    for i, j in edges:
        routes[j] = routes[i]+(j,)
    steps = []
    for i, j in moves:
        x, y = routes[i], routes[j]
        common = sum(a == b for a, b in zip(x, y))
        steps.extend(source.transpose(x[common-1:][::-1]+y[common:]))
    return stock, steps


def book(word, field, i, j):
    sign = 1 if (i, j) in field else -1
    edge = (i, j) if sign == 1 else (j, i)
    f = sign*field[edge]
    item = source.swap_term(word[i], word[j], f)
    word[i], word[j], field[edge] = item.left, item.right, sign*item.flux
    return item.flux**2-f*f


@cache
def prepare(m):
    p, _, edges = layout(m)
    stock, steps = plan(m)
    a, b = p[:2]
    choices = source.repair_terms(stock[a], stock[b], 0)
    preparations = []
    for term in choices:
        word, field = stock.copy(), dict.fromkeys(edges, 0)
        word[a], word[b], field[a, b] = term.left, term.right, term.flux
        if ({word[a], word[b]} != {U, L} or abs(F(term.amplitude)) != F(1, 2)
                or term.collar not in ((0, -2), (1, -2))):
            raise ValueError("Incorrect strict term")
        if word[b] == L:
            book(word, field, a, b)
        before = Counter(word.values())
        for i, j in steps:
            book(word, field, i, j)
        if before != Counter(word.values()) or source.cuts(edges, stock, word) != field:
            raise ValueError("A charged preparation changed inventory or missed a flux")
        if [word[i] for i in p] != [L]+[0]*(len(p)-1) or [word[i] for i in STORE] != [L, 0]:
            raise ValueError("Wrong launch or storage vacancy")
        preparations.append((word, field))
    if len(preparations) != 4 or any(x != preparations[0] for x in preparations):
        raise ValueError("Incomplete sharp alignment")
    return preparations[0]


def park(m):
    p, _, _ = layout(m)
    w, f = (a.copy() for a in prepare(m))
    route = (p[0],)+STORE
    work = sum(book(w, f, i, j) for i, j in source.transpose(route))
    if any(w[j] for j in p) or w[STORE[-1]] != L:
        raise ValueError("The charged activation is still present")
    return work


@cache
def costs(m):
    """Changes of squared readings from storage on one and the same inventory."""
    p, _, _ = layout(m)
    w, f = (a.copy() for a in prepare(m))
    out = [-park(m)]
    for i, j in zip(p, p[1:]):
        out.append(out[-1]+book(w, f, i, j))
    if any(v % 3 for v in out):
        raise ValueError("Nonintegral field readings")
    return tuple(v//3 for v in out)


def jacobi(m, gain=1):
    """12 H above the two-link store, one lower in a path of vacancies."""
    v = np.array(costs(m))
    d = np.diff(np.eye(len(v), dtype=np.int64), axis=0)
    return np.diag(v)+6*gain*(d.T@d)


def certificate(m):
    """Exact bounds from a bidiagonal factor, its inverse trace and interlacing."""
    t = (6, 3, 4, 4)+(3, 3, 4, 4)*(m-1)
    diag = list(t)+[1]
    for j, a in enumerate(t):
        diag[j+1] += 36//a
    check = np.diag(diag)-6*(np.eye(len(diag), k=1, dtype=int)+np.eye(len(diag), k=-1, dtype=int))
    np.testing.assert_array_equal(jacobi(m), check)
    term = total = F(1)
    for a in reversed(t):
        term = F(1, a)+F(36, a*a)*term
        total += term
    # In radians per comparison. Exposure 1/3 and integer matrix 12H.
    return 1/(36*total), 1/(36*(total-20*m))


def shutters(m):
    p, _, links = layout(m)
    w = source.fixed.archive()
    sites = {p[0], *(b for _, b in links)}
    all_links = {tuple(sorted((i, int(j)))) for i in sites
                 for j in w["peers"][i, w["enrolled"][i]]}
    return tuple(sorted(all_links-{tuple(sorted(e)) for e in links}))


def perturbed(m):
    """Relocate one colour from the first interior support to the entrance support."""
    p, b, _ = layout(m)
    w, f = (a.copy() for a in prepare(m))
    a, y = b[1][0], b[0][0]
    if w[a] != 1 or w[y] != U:
        raise ValueError("Missing one-third control")
    for i, j in source.transpose((a, p[1], p[0], y)):
        book(w, f, i, j)
    if f[p[:2]] != -2 or sum(book(w, f, i, j) for i, j in source.transpose((p[0],)+STORE)):
        raise ValueError("Changed the storage comparison")
    for i, j in source.transpose((p[0],)+STORE):
        book(w, f, i, j)
    v = [0]
    for i, j in zip(p, p[1:]):
        v.append(v[-1]+book(w, f, i, j))
    np.testing.assert_array_equal(v, 3*np.array(costs(m))+np.r_[0, np.full(4*m, 6)])
    return jacobi(m)+np.diag([0]+[2]*4*m)


if __name__ == "__main__":
    print(json.dumps({m: dict(bounds=list(map(float, certificate(m))), sites=layout(m)[0],
                              shutters=shutters(m), loader_steps=len(plan(m)[1]))
                      for m in range(1, 17)}))
