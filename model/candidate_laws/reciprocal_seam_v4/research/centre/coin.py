"""One owner holds the coherent choice of the strict write. No centre ledger."""

from typing import NamedTuple

from ..work.rule import exchange
from .flight import OFFSET, TRIPLE, STAY, MOVE, replace, Word


class Marked(NamedTuple):
    upper: int
    lower: int
    choice: int
    electric: bytes


def offer(w, i, j, k, cap):
    """One strict pair. Only the two holders consult their own marks."""
    u, c, r, f = w
    if r not in (i, j) or i in TRIPLE or j in TRIPLE:
        return w
    if {u, c} == {i, j}:
        return w._replace(choice=i + j - r)
    if u in (i, j):
        return w._replace(upper=i + j - u)
    if c in (i, j):
        x = f[k] - OFFSET
        out = exchange(5 if c == i else 0, 5 if c == j else 0, x, cap - x * x)
        if out.admitted:
            return w._replace(
                lower=i + j - c, electric=replace(f, k, int(out.term.flux) + OFFSET)
            )
    return w


def project(w, data):
    u, c = w.at[-2:]
    r = w.coin
    if r == -1:
        first, direction = data[3][u, c][0]
        r = data[1][first][int(direction == 1)]
    return Marked(u, c, r, w.electric)


def expand(w, data):
    u, c, r, f = w
    path = data[3][u, c]
    z = bytearray(data[5])
    for k, s in path:
        z[k] = (z[k] + 3) % 6
    word = Word(TRIPLE + (u, c), r if r in (u, c) else -1, f, bytes(z))
    assert project(word, data) == w
    return word


def propagate(data, cap=9, count=17):
    """Evaluate the compressed law alone, scheduling only its enabled local gates."""
    edges, slots, initial = data[1], data[2], data[4]
    visits = [[] for _ in data[0]]
    for k, (i, j) in enumerate(edges):
        visits[i].append(k)
        visits[j].append(k)
    k = slots[0, 4][0]
    original = bytes(v + OFFSET for v in initial)
    shifted = replace(original, k, original[k] + 3)
    v = {}
    for r in (0, 4):
        v[Marked(0, 4, r, shifted)] = 0.5
        v[Marked(4, 0, r, original)] = -0.5
    for n in range(count):
        pending = [{} for _ in range(len(edges) + 1)]

        def add(w, a, after):
            j = next((j for j in visits[w.choice] if j > after), len(edges))
            pending[j][w] = pending[j].get(w, 0) + a

        for w, a in v.items():
            add(w, a, k if n == 0 else -1)
        for idx, (i, j) in enumerate(edges):
            for w, a in pending[idx].items():
                if not a:
                    continue
                y = offer(w, i, j, idx, cap)
                if y == w:
                    add(w, a, idx)
                else:
                    add(w, STAY * a, idx)
                    add(y, MOVE * a, idx)
        v = {w: a for w, a in pending[-1].items() if a}
        yield v
