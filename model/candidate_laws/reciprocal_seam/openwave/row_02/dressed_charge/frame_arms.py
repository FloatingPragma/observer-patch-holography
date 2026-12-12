"""Thirty disjoint vacancy preparations and phase-matched transfers of the lower."""

from collections import deque
from functools import cache
import json
from operator import index

import numpy as np

from ....electric import ElectricField, swap_term
from . import native_arm as source

SIZE = 30


@cache
def graph():
    w = source.fixed.archive()
    return tuple(tuple(map(int, row[used])) for row, used in
                 zip(w["peers"], w["enrolled"], strict=True))


def paths(i, length, used):
    if not length:
        yield ()
        return
    for j in graph()[i]:
        if j not in used:
            for tail in paths(j, length-1, used | {j}):
                yield (j,)+tail


def grow(path, arms, used):
    sizes = (3, 4, 3, 1, 3, 1, 3, 4, 2)
    k = len(path)-1
    i = path[-1]
    if k == 8:
        for branch in paths(i, sizes[k], used):
            yield path, arms+(branch,)
        return
    for j in graph()[i]:
        if j in used or (k < 7 and len(graph()[j]) != 3):
            continue
        for branch in paths(i, sizes[k], used | {j}):
            yield from grow(path+(j,), arms+(branch,), used | {j} | set(branch))


def options(a, b, busy):
    used = busy | {a, b}
    for spare in paths(a, 3, used):
        for first in paths(a, 3, used | set(spare)):
            for path, arms in grow((a, b), (first,), used | set(spare) | set(first)):
                yield path, arms, spare


@cache
def copies():
    """Choose the first disjoint completions in source-address and gateway order."""
    w, g = source.fixed.archive(), graph()
    with np.load(source.fixed.fork.JOURNAL, allow_pickle=False) as journal:
        rows, e = journal["primary_rows"], journal["electric"]
    found, busy = [], set()
    for a0, s0 in zip(*np.where(rows[:, 4:7] >> 4 == 1), strict=True):
        a, s = int(a0), int(s0)
        b, t = int(w["peers"][a, s]), int(w["back"][a, s])
        if (a in busy or b in busy or len(g[a]) != 3 or len(g[b]) != 3
                or tuple(rows[a, :2]) != (2, 1) or tuple(rows[b, :2]) != (0, 1)
                or e[a, 6] != -3 or e[b, 6] != 0):
            continue
        np.testing.assert_array_equal(rows[[a, b], 4+np.array((s, t))] >> 4, [1, 1])
        np.testing.assert_array_equal(e[[a, b], [s, t]], [0, 0])
        entry = next(options(a, b, busy), None)
        if entry:
            path, arms, spare = entry
            found.append(entry)
            busy.update(path+sum(arms, ())+spare)
        if len(found) == SIZE:
            if len(busy) != 36*SIZE:
                raise ValueError("An owner was reused")
            return tuple(found)
    raise ValueError("Incomplete strict address set")


def support():
    return tuple(path for path, _, _ in copies())


def connect():
    """Join one more tree at a time by the shortest available enrolled route."""
    homes = [set(p+sum(a, ())+s) for p, a, s in copies()]
    used = homes.pop(0)
    links = []
    while homes:
        goals = set.union(*homes)
        queue = deque(sorted(used))
        parent = dict.fromkeys(used)
        while queue:
            i = queue.popleft()
            if i in goals:
                used.update(homes.pop(next(k for k, members in enumerate(homes) if i in members)))
                while parent[i] is not None:
                    links.append((parent[i], i))
                    used.add(parent[i])
                    i = parent[i]
                break
            for j in graph()[i]:
                if j not in parent:
                    parent[j] = i
                    queue.append(j)
        else:
            raise ValueError("No registered route joins these charges")
    return links


def book(word, flux, i, j):
    i, j = min(i, j), max(i, j)
    old = flux[i, j]
    t = swap_term(word[i], word[j], old)
    word[i], word[j], flux[i, j] = t.left, t.right, t.flux
    return t.flux**2-old**2


@cache
def blank():
    """Store all thirty lowers one link from the mobile paths on the connected tree."""
    link = connect()
    flux = {tuple(sorted(e)): 0 for e in link}
    word = dict.fromkeys(sum(link, ()), 0)
    initial = word.copy()
    p, a = source.source(True)
    source.sharp(True, True)
    origin = source.plan(True, True)[2]
    prepared = source.launches(True, True)[0]
    for path, arms, spare in copies():
        rename = dict(zip(p+sum(a, ())+(13, 5), path+sum(arms, ())+spare[:2], strict=True))
        word[spare[2]] = initial[spare[2]] = 0
        initial.update({rename[i]: label for i, label in origin.items()})
        word.update({rename[i]: label for i, label in prepared.labels.items()})
        for (i, j), value in prepared.flux.items():
            l, r = rename[i], rename[j]
            flux[min(l, r), max(l, r)] = value if l < r else -value
        flux[tuple(sorted(spare[1:]))] = 0
        for i, j in source.transpose(spare):
            if book(word, flux, i, j):
                raise ValueError("Unexpected charge in upper custody")
        if book(word, flux, path[0], spare[0]) != 9 or any(word[i] for i in path):
            raise ValueError("Storage did not empty the whole mobile path")
    if len(flux)+1 != len(word) or any(j not in graph()[i] for i, j in flux):
        raise ValueError("Not a registered tree")
    meter = ElectricField(flux, flux)
    if meter.divergence() != {i: source.Q[v]-source.Q[initial[i]] for i, v in word.items()}:
        raise ValueError("Incorrect initial cuts")
    return word, flux


@cache
def basis(k):
    word, f = (x.copy() for x in blank())
    p, _, s = copies()[k]
    if book(word, f, p[0], s[0]) != -9:
        raise ValueError("Wrong incoming field")
    return word, f


def closed():
    word, f = blank()
    all_links = {tuple(sorted((i, j))) for i in word for j in graph()[i]}
    return tuple(sorted(all_links-f.keys()))


@cache
def standing():
    """Rebuild the mobile matrix in each arm, subtracting the all-parked cost."""
    reference = sum(f*f for f in blank()[1].values())
    d = np.diff(np.eye(9, dtype=int), axis=0)
    x = np.array([1, 0, -1, 0, 1, 0, -1, 0, 1])
    for k, path in enumerate(support()):
        word, f = (a.copy() for a in basis(k))
        delta = [sum(v*v for v in f.values())-reference]
        for i, j in zip(path, path[1:]):
            delta.append(delta[-1]+book(word, f, i, j))
        h = np.diag(delta)+18*d.T@d
        np.testing.assert_array_equal(h@x, 9*x)
        np.testing.assert_array_equal(h.diagonal(), [9, 6]*4+[9])
    return reference


def adjacency(edges):
    adj = {}
    for i, j in edges:
        adj.setdefault(i, []).append(j)
        adj.setdefault(j, []).append(i)
    return adj


@cache
def contacts():
    """Contract nearest-slot regions to get a tree on the thirty entrances."""
    adj = adjacency(blank()[1])
    ids = {p[0]: k for k, p in enumerate(support())}
    todo = deque(ids)
    while todo:
        i = todo.popleft()
        for j in adj[i]:
            if j not in ids:
                ids[j] = ids[i]
                todo.append(j)
    return tuple(sorted({tuple(sorted((ids[i], ids[j]))) for i, j in blank()[1]
                         if ids[i] != ids[j]}))


def route(edges, a, b):
    adj = adjacency(edges)
    queue = deque([(a,)])
    while queue:
        path = queue.popleft()
        if path[-1] == b:
            return path
        for j in adj[path[-1]]:
            if j not in path:
                queue.append(path+(j,))
    raise ValueError("Disconnected")


def program(i):
    if i == -1:
        return ()
    j, k = contacts()[i]
    p, _, s = copies()[j]
    q, _, t = copies()[k]
    return tuple(source.transpose(route(blank()[1], p[0], q[0]))+
                 source.transpose(route(blank()[1], s[0], t[0])))


def moved(k, i):
    return sum(contacts()[i])-k if i >= 0 and k in contacts()[i] else k


@cache
def raw(i):
    """Integer polynomial in the active-arm bits of the excess integrated squares."""
    word, f = blank()
    unit = np.eye(SIZE+1, dtype=np.int64)[0]
    q = {s: source.Q[v]*unit for s, v in word.items()}
    e = {edge: v*unit for edge, v in f.items()}
    for k, (p, _, d) in enumerate(copies(), 1):
        a, b = p[0], d[0]
        q[a][k], q[b][k] = -3, 3
        e[min(a, b), max(a, b)][k] = -3 if a < b else 3

    tags = {s: s for s in word}
    order = [0]+[1+moved(k, i) for k in range(SIZE)]
    expected = {edge: vector[order] for edge, vector in e.items()}
    gram = np.zeros((SIZE+1, SIZE+1), dtype=np.int64)
    swaps = program(i)
    for index_step, edge in enumerate(swaps):
        # Each change persists to the final step.
        remaining = len(swaps)-index_step
        a, b = sorted(edge)
        tags[a], tags[b] = tags[b], tags[a]
        before = e[a, b]
        after = before+q[b]-q[a]
        q[a], q[b], e[a, b] = q[b], q[a], after
        gram += remaining*(np.outer(after, after)-np.outer(before, before))
    perm = {s: s for s in word}
    if i != -1:
        j, k = contacts()[i]
        p, _, s = copies()[j]
        r, _, t = copies()[k]
        for x, y in ((p[0], r[0]), (s[0], t[0])):
            perm[x], perm[y] = y, x
    if tags != perm or any(not np.array_equal(e[x], expected[x]) for x in e):
        raise ValueError("A stock or signed field did not follow the permutation")

    # n_k^2=n_k. Retain all off-diagonal terms until the complete route is checked.
    linear = tuple(map(int, np.diag(gram)[1:]+2*gram[0, 1:]))
    mixed = {(int(j), int(k)): 2*int(gram[j+1, k+1]) for j, k in
             zip(*np.nonzero(np.triu(gram[1:, 1:], 1)), strict=True)}
    if set(mixed) != (set() if i == -1 else {contacts()[i]}):
        raise ValueError("Unexpected shared currents")
    return int(gram[0, 0]), linear, sum(mixed.values())


def masks(i):
    """Toggle the indicated slots before and after each complete paired exchange."""
    j, k = (0, 1) if i == -1 else contacts()[i]
    rows = []
    signs = np.zeros(SIZE, dtype=int)
    cross = 0
    for r, (x, y, duration) in enumerate(((0, 0, 1), (0, 0, 1), (1, 0, 2), (0, 1, 2), (1, 1, 2))):
        mask = [m for m in range(SIZE) if (y if m == k else x)]
        before = tuple(moved(m, i) if r % 2 else m for m in mask)
        after = tuple(moved(m, i) for m in before)
        rows.append((before, after, duration))
        signs[mask] += duration
        cross += duration*x*y
    if not np.all(signs == 4) or cross != 2:
        raise ValueError("Incomplete averaging of the shared currents")
    return tuple(rows)


@cache
def calibration():
    """Equal dwell and integrated squares for all binary fillings on all gate settings."""
    reference = standing()
    for a in range(6):
        for b in range(6):
            w = swap_term(a, b)
            if (w.left, w.right, w.amplitude, w.flux) != (b, a, 1, source.Q[b]-source.Q[a]):
                raise ValueError("The affine charge update or its amplitude changed")
    settings = range(-1, SIZE-1)
    sides = copies()[0][1]
    units = (sides[0][:2], sides[1][1:3])
    word, f = (a.copy() for a in blank())
    for link, cost in zip(units, (21, 1), strict=True):
        if (book(word, f, *link), book(word, f, *link)) != (cost, -cost) or (word, f) != blank():
            raise ValueError("The side pulse did not give its calibrated cost")
    extra = {}
    for i in settings:
        base, linear, mixed = raw(i)
        extra[i] = 8*base+4*sum(linear)+2*mixed
    target = max(extra.values())
    periods, gates = [], {}
    for i in settings:
        holds = divmod(target-extra[i], 21)
        steps = program(i)
        length = 20+8*len(steps)+sum(t+1 for t in holds if t)
        periods.append(length+length % 2)
        gates[i] = dict(rows=masks(i), support=tuple(zip(units, holds)), swaps=steps)
    duration = max(periods)
    return gates, duration, duration*(reference-9*SIZE//2)+target


def schedule(i):
    """Yield disjoint moves and the number of field steps to the next command."""
    gates, duration, _ = calibration()
    gate = gates[i]
    rails = tuple((path[0], spare[0]) for path, _, spare in copies())
    swaps = gate["swaps"]
    for row, (pre, post, w) in enumerate(gate["rows"]):
        yield tuple(e for k, e in enumerate(rails) if k not in pre), 1
        yield rails, 1
        # The reverse traversal exchanges the same sites. Its first and last
        # words have equal costs, so the integrated squares run backwards too.
        for edge in (swaps[::-1] if row % 2 else swaps):
            yield (edge,), w
        yield tuple(e for k, e in enumerate(rails) if k not in post), 1
        yield rails, 1
    tail = duration-20-8*len(swaps)
    events = {0: list(rails), tail//2: list(rails)}
    onset = 0
    for side, dwell in gate["support"]:
        if dwell:
            events.setdefault(onset, []).append(side)
            events.setdefault(onset+dwell, []).append(side)
            onset += dwell+1
    times = sorted(events)
    for t, end in zip(times, times[1:]+[tail], strict=True):
        yield tuple(events[t]), end-t


def transfer(permutation):
    """Route input k to permutation[k]. Each gate moves both first and store stocks."""
    perm = tuple(map(index, permutation))
    if sorted(perm) != list(range(SIZE)):
        raise ValueError("Expected a permutation of the 30 mobile arms")
    chosen, at, edges = [], list(range(SIZE)), list(contacts())
    while edges:
        leaf = min(i for i, neighbors in adjacency(edges).items() if len(neighbors) == 1)
        origin = at.index(perm.index(leaf))
        path = route(edges, origin, leaf)
        for i, j in zip(path, path[1:]):
            chosen.append(contacts().index((min(i, j), max(i, j))))
            at[i], at[j] = at[j], at[i]
        edges.remove(next(pair for pair in edges if leaf in pair))
    if [at.index(k) for k in range(SIZE)] != list(perm):
        raise ValueError("Incorrect transport")
    _, duration, cost = calibration()
    n = SIZE*(SIZE-1)//2
    return dict(gates=tuple(chosen)+(-1,)*(n-len(chosen)), steps=n*duration, squares=n*cost)


if __name__ == "__main__":
    gates, steps, squares = calibration()
    print(json.dumps(dict(journal_sha256=source.fixed.fork.JOURNAL_SHA, panels=copies(),
                          connectors=connect(), closed=closed(), contacts=contacts(), gates=gates,
                          steps_per_gate=steps, squares_per_gate=squares), indent=2))
