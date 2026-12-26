"""Can two sets of *exterior* listeners read the phase inside a trap?"""

from hashlib import sha256
import json
from math import fsum, log1p
from multiprocessing import Pool
import sys

from . import law, order, panels, reader
from ..janus_turn.reader import MAJORITY, dot, signed


FACES = ((0, 4), (58, 61), (1, 3), (5, 7), (9, 11), (13, 15),
         (17, 19), (29, 31), (37, 39), (45, 47), (53, 55), (65, 67))
PAIRS = ((0, 3), (5, 14), (17, 10), (18, 13),
         (56, 60), (57, 68), (72, 62), (76, 69))
ENTRIES = (2, 5, 8, 11)
FIRST, COUNT = 44230000, 2048


def prepared(near, case):
    marks = [slot for h, j in FACES for slot in panels.ring(near, h, near[h].index(j))]
    for pair in PAIRS:
        for i, h in enumerate(pair):
            if case & (1 << i):
                marks.append(3*h+near[h].index(pair[1-i]))
    return tuple(sorted(marks))


def prediction(case, side, r):
    # At receipt 1 the sender was on the other side. The route at r
    # uses the vote on receipt r-1.
    sender = (side+r-1) % 2
    return MAJORITY + (-reader.BIAS if case & (1 << sender) else reader.BIAS)


def channels(near, side):
    for pair in PAIRS:
        h = pair[side]
        k = near[h].index(pair[1-side])
        senders = [near[h][(k+i) % 3] for i in (-1, 1)]
        yield k, tuple((j, near[j].index(h)) for j in senders)


def exterior(k, ports, listeners, r):
    """Two previous B directions and one fresh A. The endpoints stay hidden."""
    inputs = []
    copies = []
    for j, slot in ports:
        prior = listeners[j][r-1][0]
        inputs.append(signed(prior[2+2*((slot+prior[0]) % 3)]))
        copies.append(listeners[j][r+1][1][slot])
    if copies[0] != copies[1]:
        raise ValueError("Exterior copies disagree")
    page = copies[0]
    return (*inputs, signed(page[1+2*((k-page[0]) % 3)]))


def contrast(p, q, a):
    x, y = dot(a, p), dot(a, q)
    if x == y == -1:
        raise ValueError("Both routes impossible")
    return (x-y)/(2+x+y)


def audit(data, marks):
    """Every addressed sign must agree with the predicted stationary or swapped sign."""
    near = data["near"]
    edges = reader.wiring(near)
    occupied = set(marks)
    exchange = set()
    for left, right in PAIRS:
        a = 3*left+near[left].index(right)
        b = 3*right+near[right].index(left)
        if (a in occupied) != (b in occupied):
            exchange.update((a, b))
    for r, opening, incoming, _ in reader.audit(data, "scatter"):
        if r == 1 and {i for i, bit in enumerate(x for row in opening for x in row) if bit < 0} != occupied:
            raise ValueError("Unexpected launch")
        if any((bit < 0) != (3*j+k in occupied)
               for row, links in zip(incoming, edges, strict=True)
               for bit, (j, k) in zip(row, links, strict=True)):
            raise ValueError("The trapped signs left the predicted contacts")
        occupied ^= exchange


def experiment(kernel, pool, case, count=COUNT):
    near = law.network.levels()[1][0].across.tolist()
    marks = prepared(near, case)
    digest = sha256()
    values = [[[] for _ in ENTRIES] for _ in range(2)]
    args = [(seed, marks) for seed in range(FIRST, FIRST+count)]
    routes = [list(channels(near, side)) for side in range(2)]
    for line, data in order.verified(kernel, "scatter", args, pool):
        digest.update(line)
        for side, pairs in enumerate(routes):
            views = {j: data["books"][j] for _, ports in pairs for j, _ in ports}
            for xs, r in zip(values[side], ENTRIES, strict=True):
                xs.extend(contrast(*exterior(k, ports, views, r)) for k, ports in pairs)
        audit(data, marks)

    scores = []
    for side, group in enumerate(values):
        rows = []
        for r, xs in zip(ENTRIES, group, strict=True):
            means = [prediction(model, side, r) for model in range(4)]
            rows.append([fsum(log1p(m*x) for x in xs) for m in means])
        scores.append(rows)
    return dict(case=case, first=FIRST, count=count, digest=digest.hexdigest(), scores=scores)


if __name__ == "__main__":
    with Pool(10) as pool:
        arms = [experiment(sys.argv[1], pool, case) for case in range(4)]
    print(json.dumps(arms, indent=2))
