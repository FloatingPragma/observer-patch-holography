"""Use a single lower twice to apply a joint phase. Keep every electric write."""

from collections import deque

import numpy as np

from ..... import dynamics
from .....openwave.row_26 import screen_patch
from .charge import DIRECTION, PITCH


JOINT = np.array([2., 1., 2.])/3


def paths(origin, links):
    parents = {origin: None}
    todo = deque([origin])
    while todo:
        current = todo.popleft()
        for other in links[current]:
            if other >= 0 and other not in parents:
                parents[other] = current
                todo.append(other)
    return parents


def route(a, b, parents):
    first = []
    position = {}
    while a is not None:
        position[a] = len(first)
        first.append(a)
        a = parents[a]
    last = []
    while b not in position:
        last.append(b)
        b = parents[b]
    return first[:position[b]+1]+last[::-1]


def round_trip(size):
    """Report the exact increment on each link relative to the starting field."""
    word = [5]+[0]*(size-1)+[4]
    increments = [0]*size

    def transfer(i):
        moved = dynamics.swap_term(word[i], word[i+1], increments[i])
        word[i], word[i+1], increments[i] = moved.left, moved.right, moved.flux

    for k in range(size):
        transfer(k)
    if word[-1] != 5 or increments != [3]*size:
        raise ValueError("Lower or electric write did not arrive")
    for k in reversed(range(size)):
        transfer(k)
    if word != [5]+[0]*(size-1)+[4] or any(increments):
        raise ValueError("Failure to restore electrostatic records")


def phases(data, direction):
    """Two reads of the charge with fixed terminal scores."""
    x, y, z = data.optics.T
    settings = np.stack((np.column_stack((x, y-z)), np.column_stack((x, y+z))), axis=1)
    scores = np.empty((len(data.labels), 2))
    scores[data.terminals] = settings
    active = scores[data.terminals]
    if np.max(abs(active-settings)) > 1e-8:
        raise ValueError("A terminal needs different scores on different pairs")
    u, v, w = direction
    phase_a = PITCH*(active[:, 0] @ [u, (v-w)/2])
    phase_b = PITCH*(active[:, 1] @ [0., (v+w)/2])
    return np.exp(1j*phase_a), np.exp(1j*phase_b)


def compare(data):
    names, links, _ = screen_patch.read()
    tree = paths(np.searchsorted(names, data.homes[0]), links)
    steps = []
    for a, b in np.searchsorted(names, data.labels)[data.terminals]:
        path = route(a, b, tree)
        if path[0] != a or path[-1] != b or len(set(path)) != len(path):
            raise ValueError("Check path")
        steps.append(len(path)-1)
    for length in set(steps):
        round_trip(length)

    error = 0.
    for direction in (DIRECTION, JOINT, *np.eye(3)):
        left, right = phases(data, direction)
        joint = np.exp(1j*PITCH*(data.positions @ direction))
        error = max(error, float(max(abs(left*right-joint))))
    if error > 1e-8:
        raise ValueError("Phase disagreement")
    return dict(shortest=min(steps), longest=max(steps), distinct=len(set(steps)),
                error=error, single=[len(np.unique(x)) for x in data.terminals.T])
