"""Local actions on a moving two-state label and stationary port memories."""

from collections import Counter, defaultdict
from dataclasses import dataclass

import numpy as np


I = np.eye(2, dtype=complex)
AXES = np.array([[[0, 1], [1, 0]], [[0, -1j], [1j, 0]], [[1, 0], [0, -1]]])


def half_turn(vector):
    n = np.asarray(vector, dtype=float)
    return -1j*np.einsum("i,ijk->jk", n/np.linalg.norm(n), AXES)


@dataclass(frozen=True)
class Junction:
    h: int
    a: int
    b: int
    c: int
    mate: int
    ports: dict
    link: dict
    frame: np.ndarray
    direct: dict | None = None


def frame(first, second):
    """Construct a shared triad from two calibrated lines at the hub."""
    x = np.asarray(first, float)
    y = np.asarray(second, float)
    x = x/np.linalg.norm(x)
    z = np.cross(x, y)
    if not np.linalg.norm(z) > 1e-6*np.linalg.norm(y):
        raise ValueError("Unresolved plane at the hub")
    z = z/np.linalg.norm(z)
    return np.array([x, np.cross(z, x), z])


def junction(book, side):
    h, a = book.tips[side]
    neighbours = defaultdict(set)
    links = {}
    for route in book.routes[side][0]:
        for x, y in route:
            neighbours[x].add(y)
            neighbours[y].add(x)
            links[x, y] = half_turn(book.vectors[x, y])
            links[y, x] = links[x, y].conj().T
    if max(map(len, neighbours.values())) > 3:
        raise ValueError("Too many active links for three perpendicular turns")
    # The outer leg has one further neighbour on the enrolled cycles.
    c, = neighbours[h].intersection({1194, 1205})
    b, = neighbours[h]-{a, c}
    mate, = neighbours[b]-{h}
    if mate in {h, a, c, *book.tips[1-side]}:
        raise ValueError("The opening could meet an occupied holder")
    axes = frame(book.vectors[h, a], book.vectors[h, b])
    return Junction(h, a, b, c, mate, {x: sorted(v) for x, v in neighbours.items()}, links,
                    np.einsum("ab,bij->aij", axes, AXES))


def slot(data, x, y, enabled):
    """The control with parallel axes still performs one turn per endpoint."""
    k = data.ports[x].index(y)
    if data.direct is not None:
        return data.direct[x][k]
    return data.frame[k if enabled else 0]


def arrive(memory, data, i, j, enabled):
    for x, y in ((i, j), (j, i)):
        memory[x] = slot(data, x, y, enabled) @ memory.get(x, I)


def close(memory):
    """On the tested words every local product must return to a scalar."""
    phase = 1.
    for op in memory.values():
        unit = np.trace(op)/2
        if abs(abs(unit)-1) > 1e-12 or np.linalg.norm(op-unit*I) > 1e-12:
            raise ValueError("An endpoint can retain the route")
        phase *= unit
    return phase


def passage(data, route, enabled):
    """Propagate the carried label and all local memories on a one-charge path."""
    at = route[0][0]
    memory, flux = {}, Counter()
    op = I
    for i, j in route:
        if at != i:
            raise ValueError("Missing charge")
        arrive(memory, data, i, j, enabled)
        op = data.link[i, j] @ op
        flux[min(i, j), max(i, j)] += 1 if i < j else -1
        at = j
    if at != route[0][0] or any(flux.values()):
        raise ValueError("Unreturned electric write")
    return close(memory)*op


def branch(data, start, order, enabled=True, park=True):
    """Full two-input operation in the root frame. Keep the parked output too."""
    h, a, b, c = data.h, data.a, data.b, data.c
    if start not in (h, a):
        raise ValueError("Start on the paid contact")
    # The second source writes one full link b--mate. Signs here count
    # translations in the direction of a moving charge of the given species.
    flux = Counter()
    memory = {}

    def write(i, j):
        flux[min(i, j), max(i, j)] += 1 if i < j else -1

    def load():
        return sum(x*x for x in flux.values())

    # Creation changes the charge at b by the negative divergence of a transport.
    write(data.mate, b)
    stack = {start: (0, I if start == h else data.link[h, a]), b: (1, data.link[h, b])}
    peak = load()

    def move(i, j):
        nonlocal peak
        if i not in stack or j in stack:
            raise ValueError("Illegal occupied or empty move")
        token, op = stack.pop(i)
        stack[j] = token, data.link[i, j] @ op
        arrive(memory, data, i, j, enabled)
        write(i, j)
        peak = max(peak, load())

    if start == h and park:
        move(h, a)
    for k in order:
        leaf = (a, b, c)[k]
        if h in stack:
            move(h, leaf)
        else:
            move(leaf, h)
    if start == h and park:
        move(a, h)
    if set(stack) != {start, b}:
        raise ValueError("Unrestored position")
    write(b, data.mate)
    if any(flux.values()):
        raise ValueError("The source failed to recover its field")

    # Read each output in its calibrated local frame. No particle names or
    # tracking bits enter a sign. The column index specifies the prepared input.
    u, v = stack[start], stack[b]
    x = u[1] if start == h else data.link[a, h] @ u[1]
    y = data.link[b, h] @ v[1]
    out = np.empty((4, 4), complex)
    for i in range(4):
        bits = i//2, i % 2
        out[:, i] = np.kron(x[:, bits[u[0]]], y[:, bits[v[0]]])
    return close(memory)*out, peak


def compare(data, start, enabled=True):
    exchange, first = branch(data, start, (0, 2, 1, 0, 2, 1), enabled)
    reverse, second = branch(data, start, (0, 2, 1, 1, 2, 0), enabled)
    return reverse.conj().T @ exchange, max(first, second)
