"""Infer reciprocal contacts by first-sign listeners and isolated neutral messages."""

from collections import deque

import numpy as np

from ..... import dynamics
from .....openwave.row_26 import screen_patch
from .....openwave.row_27 import mark_fields, mark_scale
from . import survey


def rotate(n):
    return (n//7+n) % 3


def resolution(panel):
    """Retain forced matches from either end. Require one peer per slot."""
    _, candidates = mark_scale.match(panel)
    locks = {}
    while True:
        before = len(locks)
        for key, choices in candidates.items():
            if key in locks:
                if locks[key] not in choices:
                    raise ValueError("Incompatible signs")
                continue
            possible = choices-locks.keys()
            if not possible:
                raise ValueError("Conflicting contacts")
            if len(possible) == 1:
                peer, = possible
                locks[key] = peer
                locks[peer] = key
        if before == len(locks):
            return locks


def decode(nodes, locks, origin, parity):
    result = {origin: (0, (0, 0, 0))}
    queue = deque([origin])
    edges = {}
    while queue:
        x = queue.popleft()
        offset, position = result[x]
        row = [-1]*3
        for slot in range(3):
            if (x, slot) not in locks:
                continue
            y, reverse = locks[x, slot]
            if locks[y, reverse] != (x, slot) or parity[x] == parity[y]:
                raise ValueError("Inconsistent comparison")
            axis = (slot+offset) % 3
            row[axis] = y
            target = list(position)
            target[axis] += 1-2*parity[x]
            value = (axis-reverse) % 3, tuple(target)
            if y in result and result[y] != value:
                raise ValueError("Unresolved turn or position")
            if y not in result:
                queue.append(y)
                result[y] = value
        edges[x] = row
    if set(result) != set(nodes):
        raise ValueError("Missing connection to the reference")
    return edges, result


def compare(data):
    names, links, h = screen_patch.read()
    ports, areas = mark_fields.chart()
    parity = {int(n): int(p) for n, p in zip(names, h, strict=True) if n in ports}
    eligible = {p: [n for n in parity if parity[n] == p and len(
        mark_fields.known(ports[n], areas)) == 3] for p in (0, 1)}
    groups = {p: [n for n in parity if parity[n] == p] for p in (0, 1)}
    panels = [mark_scale.signs(eligible[p], groups[1-p], ports, areas, rotate) for p in (0, 1)]
    one = sum(len(x) == 1 for x in mark_scale.match(panels[0])[1].values())
    locks = resolution(panels[0] | panels[1])
    recovered = len(locks)//2
    # Fresh isolated trials. No name is needed to choose the sender's live slot.
    test = dynamics.Sector([(0, 1)], {0: 4, 1: 0}, [0])
    if abs(test.distribution(2)[(0, 4)]-1) > 1e-14:
        raise ValueError("No certain arrival")
    remaining = 0
    for n in groups[0]:
        for k, other in enumerate(links[np.searchsorted(names, n)]):
            key = n, (k+rotate(n)) % 3
            if other < 0 or key in locks:
                continue
            # The receiver reports its own name and the slot it serviced.
            peer = int(names[other])
            answer = peer, (k+rotate(peer)) % 3
            if answer in locks:
                raise ValueError("Incompatible neutral tag")
            locks[key] = answer
            locks[answer] = key
            remaining += 1

    chart, frames = decode(ports, locks, data.homes[1], parity)
    inferred = np.full_like(links, -1)
    for x, row in chart.items():
        i = np.searchsorted(names, x)
        for k, y in enumerate(row):
            if y >= 0:
                inferred[i, k] = np.searchsorted(names, y)
    reached = np.searchsorted(names, sorted(chart))
    np.testing.assert_array_equal(np.sort(inferred[reached]), np.sort(links[reached]))
    slots = np.searchsorted(names, data.labels)[data.terminals]
    i, j, count = survey.routes(inferred, slots)
    np.testing.assert_array_equal(np.column_stack((i, j)), data.edges)
    np.testing.assert_array_equal(count, data.count)
    # A common cyclic change of frame cancels in each squared norm.
    counts = np.array([frames[n][1] for n in data.labels])[data.terminals]
    d = counts[i]-counts[j]
    square = (d*d).sum(axis=(1, 2))/4
    direct = ((data.optics[i]-data.optics[j])**2).sum(axis=1)
    error = float(max(abs(square-direct)))
    if error > 1e-8:
        raise ValueError("Paired lengths disagree")
    return dict(first=one, signed=recovered, additional=remaining, lengths=error,
                holders=len(chart), eligible=[len(x) for x in eligible.values()])
