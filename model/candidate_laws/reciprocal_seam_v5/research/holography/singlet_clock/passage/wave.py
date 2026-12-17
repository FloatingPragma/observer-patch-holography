"""The leading edge of a v5 release with nine charged and nine neutral sites."""

from dataclasses import dataclass

import numpy as np

from .. import charge as c
from .. import replay
from . import free, route, transfer as t

LENGTH = 36


@dataclass
class Front:
    groups: tuple
    crossings: np.ndarray
    pre: list
    post: list


def schedule():
    graph, _ = route.enrolled(route.field_extra.registration())
    groups = route.groups(graph, route.PATH)
    assert len(groups) == 4
    slot = {k: j+1 for j, g in enumerate(groups) for k in g}
    first = np.zeros((9, 9), dtype=int)
    last = first.copy()
    # Rank i must pass neutral j on edge i+j. Its right neighbour
    # must pass j first and i must pass the previous neutral first.
    for i in reversed(range(9)):
        for j in range(9):
            a = max(first[i+1, j] if i < 8 else 0, first[i, j-1] if j else 0)
            first[i, j] = a+1+(slot[i+j]-a-1) % 4
    for i in range(9):
        for j in reversed(range(9)):
            b = min(last[i-1, j] if i else LENGTH+1,
                    last[i, j+1] if j < 8 else LENGTH+1)
            last[i, j] = b-1-(b-1-slot[i+j]) % 4
    assert np.array_equal(first, last)
    assert first[0, 8] == 34
    pre, post = [], []
    for step in range(1, LENGTH+1):
        for edge in groups[(step-1) % 4]:
            if edge < 8 and step < first[edge, 0]:
                pre.append(edge)
            if edge >= 9 and step > first[edge-8, -1]:
                post.append(edge-9)
    cycle = [i for g in route.GROUPS for i in g]
    assert free.ordered(pre+post) == free.ordered(cycle*5)
    return Front(groups, first, pre, post)


def formula(offset, plan):
    """Apply the analytic map on all 420 columns. Keep the two exterior prices."""
    p = np.array([next(j for j, g in enumerate(route.GROUPS) if i in g) for i in range(8)])
    price = t.levels(offset)**2/c.release.PHASE_DENOMINATOR
    internal = np.repeat(price[:, 1:-1], 5, axis=0)
    word = free.bond_product(internal)
    phase = np.exp(-1j*(internal @ p))
    a = word(plan.pre)*phase
    b = phase.conj()[:, None]*word(plan.post)
    g = c.release.RATE
    w = np.hypot(g, np.diff(price, axis=1)/2)
    envelope = np.prod(g*np.sin(w)/w, axis=1)**9
    # For each neutral count full prices at the ends, half at the crossings.
    times = plan.crossings
    left = np.sum(LENGTH+.5-times[0])
    right = np.sum(times[-1]-.5)
    assert np.all(LENGTH+(times[:-1]-times[1:]).sum(axis=1) == 5*4+36)
    ends = np.exp(81j*(np.pi/2-g)-1j*(left*price[:, 0]+right*price[:, -1]))
    mid = np.repeat(ends*envelope, 5)
    excess = np.exp(-36j*internal.sum(axis=1))
    return b @ a, (b*(mid*excess)) @ a, (b*mid) @ a


def native(offset, plan, x):
    """Multiply 36 layers on every sharp name which can reach the far terminal."""
    turns = t.table()
    words = replay.words((2, 2, 2))
    q = np.asarray(replay.stored()["charges"])[words]
    field = np.column_stack((np.zeros(len(q), dtype=int), q.cumsum(axis=1)))+offset
    digit = 6**np.arange(8, -1, -1)
    code = words @ digit
    order = np.argsort(code)
    frame = replay.frame()
    y = (frame @ x.reshape(84, 5, -1)).reshape(len(words), -1)
    y = np.tile(y, (1, 2))
    occupied = np.arange(18) < 9
    pulses = {int(plan.crossings[i+1, 0]): i for i in range(8)}
    pre, post = [], []
    for step in range(1, LENGTH+1):
        active = plan.groups[(step-1) % 4]
        cuts = occupied.cumsum()
        out = occupied.copy()
        for edge in range(17):
            rank = cuts[edge]
            level = 9+field[:, rank]
            a, b = occupied[edge:edge+2]
            if edge not in active or (not a and not b):
                y *= turns[level, 4, 4, 0, None]
            elif a and not b:
                assert plan.crossings[rank-1, edge-rank+1] == step
                y *= turns[level, words[:, rank-1], 4, 1, None]
                out[edge:edge+2] = False, True
            else:
                assert a and b and edge in (rank-1, rank+8)
                (pre if edge == rank-1 else post).append(rank-1)
                u, v = words[:, rank-1:rank+1].T
                other = code+(v-u)*(digit[rank-1]-digit[rank])
                swap = order[np.searchsorted(code[order], other)]
                assert np.array_equal(code[swap], other)
                stay, move = turns[level, u, v].T
                y = stay[:, None]*y+(move[:, None]*y)[swap]
        occupied = out
        if step in pulses:
            k = pulses[step]
            assert cuts[k] == k+1 and k not in active
            y[:, x.shape[1]:] *= np.exp(36j*field[:, k+1:k+2]**2/108)
    assert pre == plan.pre and post == plan.post
    assert occupied[9:].all()
    return (frame.T @ y.reshape(84, 90, -1)).reshape(c.DIM, -1)
