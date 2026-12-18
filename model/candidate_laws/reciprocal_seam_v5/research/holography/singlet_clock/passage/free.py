"""Ten-home free comparison. No intermediate neutral read enters this experiment."""

from itertools import pairwise

import numpy as np
from scipy.linalg import expm
from scipy.sparse import csr_matrix

from .. import charge as c
from .. import meter, replay, spectrum
from . import transfer as t

LIST = ((6, 2), (7, 1, 5), (4, 8, 0), (3,))
LENGTH = 16


def slots():
    priority, _, _ = c.guide.registration()
    order = sorted(pairwise(range(10)), key=priority.get)
    layers = c.release.layers(order)
    sealed = tuple(tuple(order[k][0] for k in group) for group in layers)
    assert sealed == LIST
    return np.array([next(j for j, g in enumerate(LIST) if i in g) for i in range(9)])


def front():
    """Trace possible neutral locations and count paths, without pruning the simulation."""
    ways = np.eye(10, dtype=int)[9]
    neutral = 9
    times = np.zeros(9, dtype=int)
    pre, post = [], []
    for step in range(LENGTH):
        group = LIST[step % 4]
        for k in group:
            ways[k:k+2] = ways[k]+ways[k+1]
            if k < neutral-1:
                pre.append(k)
            if k > neutral:
                post.append(k-1)
            assert k != neutral
        if neutral-1 in group:
            neutral -= 1
            times[neutral] = step+1
        assert ways[0] == int(step >= 14)
    return times, pre, post


def ordered(words):
    """Two words are interconvertible by commuting disjoint letters if these agree."""
    return tuple(tuple(i for i in words if i in (j, j+1)) for j in range(7))


def bond_product(internal):
    blocks = []
    g = c.release.RATE
    for i in range(8):
        d = internal[:, i]
        h = np.diag(d)+g*(np.eye(c.DIM)-c.exchanges()[i])
        blocks.append(csr_matrix(np.exp(-3j*d[:, None])*expm(-1j*h)))

    def word(edges):
        v = np.eye(c.DIM, dtype=complex)
        for k in edges:
            v = blocks[k] @ v
        return v
    return word


def formula(offset):
    """Factor through the unique first arrival and compare its clock to the free cycles."""
    p = slots()
    _, pre, post = front()
    start, finish = list(np.argsort(p[:-1])), list(np.argsort(p[1:]))
    assert ordered(start+pre+post) == ordered(pre+post+finish)
    price = t.levels(offset)**2/c.release.PHASE_DENOMINATOR
    internal = np.repeat(price[:, 1:-1], 5, axis=0)
    word = bond_product(internal)
    g = c.release.RATE

    a = word(pre)*np.exp(-1j*(internal @ p[:-1]))
    b = np.exp(1j*(internal @ p[1:]))[:, None]*word(post)
    w = np.hypot(g, np.diff(price, axis=1)/2)
    envelope = np.prod(g*np.sin(w)/w, axis=1)
    ends = np.exp(9j*(np.pi/2-g)-1j*(1.5*price[:, 0]+2.5*price[:, -1]))
    mid = np.repeat(ends*envelope, 5)
    excess = np.exp(-4j*internal.sum(axis=1))
    # The second instrument adds a diagonal pulse after each prescribed crossing.
    return b @ a, (b*(mid*excess)) @ a, (b*mid) @ a


def native(offset, initial):
    """Propagate all 75,600 sharp names by the actual Collider columns on each active edge."""
    turns = t.table()
    stock = replay.words((2, 2, 2))
    names = np.vstack([np.insert(stock, i, 4, axis=1) for i in range(10)])
    digits = 6**np.arange(9, -1, -1, dtype=np.int64)
    code = names @ digits
    permutation = np.argsort(code)
    assert np.all(np.diff(code[permutation]) > 0)
    q = np.asarray(replay.stored()["charges"])[names]
    f = offset+q.cumsum(axis=1)[:, :-1]
    spectator = turns[9+f, 4, 4, 0]
    links = []
    for i in range(9):
        x, y = names[:, i:i+2].T
        other = code+(y-x)*(digits[i]-digits[i+1])
        swap = permutation[np.searchsorted(code[permutation], other)]
        assert np.array_equal(code[swap], other)
        assert np.array_equal(f[swap, i]-f[:, i], q[:, i+1]-q[:, i])
        stay, move = turns[9+f[:, i], x, y].T
        links.append((stay[:, None], move[:, None], swap))

    # First two columns remain untouched. On separate copies apply the fixed pulses.
    frame = replay.frame()
    x = np.zeros((len(names), 4), dtype=complex)
    ordinary = (frame @ initial.reshape(84, 5, 2)).reshape(-1, 2)
    x[-len(stock):] = np.tile(ordinary, (1, 2))
    times, _, _ = front()
    pulse = {int(times[i+1]): i for i in range(8)}
    readings = []
    for step in range(1, LENGTH+1):
        active = LIST[(step-1) % 4]
        x *= np.delete(spectator, active, axis=1).prod(axis=1)[:, None]
        for i in active:
            stay, move, swap = links[i]
            x = stay*x+(move*x)[swap]
        if step in pulse:
            k = pulse[step]
            x[:, 2:] *= np.exp(4j*f[:, k:k+1]**2/108)
        readings.append((abs(x)**2).reshape(10, -1, 4).sum(axis=1))
    np.testing.assert_allclose(np.sum(readings, axis=1), 1, rtol=0, atol=1e-11)
    first = x[:len(stock)].reshape(84, 90, 4)
    arrived = frame.T @ first
    np.testing.assert_allclose(frame @ arrived, first, atol=1e-13, rtol=0)
    return np.array(readings), arrived.reshape(c.DIM, 4)


def receivers():
    return tuple(tuple(k-1 for k in g if k > 0) for g in LIST)


def compare(offset):
    x, kept, _ = meter.prepare(offset)
    x /= np.sqrt(kept[-1])
    paths, z = native(offset, x)
    move, free, pulsed = formula(offset)
    np.testing.assert_allclose(z, np.column_stack((free @ x, pulsed @ x)), atol=1e-12, rtol=0)
    _, left, work = c.sweep(offset)
    _, right, _ = c.sweep(offset, groups=receivers())
    np.testing.assert_allclose(right @ move, move @ left, atol=1e-12, rtol=0)
    lines = spectrum.calibrate(left, work)
    pair = move @ lines.vectors[:, [0, 2]]
    weight = (abs(pair.conj().T @ z)**2).sum(axis=0)/paths[-1, 0]
    return paths, weight, right, z/np.sqrt(paths[-1, 0])


if __name__ == "__main__":
    for o in (0, 1):
        history, weights, _, _ = compare(o)
        print(o, history[-1, 0], weights)
