"""Identify the two-count guide response from a sharp lower's first transfer."""

from collections import Counter, deque
from hashlib import sha256
from math import hypot, log, pi, sin, sqrt
from struct import pack

import numpy as np

from ....dynamics import Sector
from .opening import FIELDS

N = 2**32
SEED = 218412
PAD = 1e-12


def line(index):
    """For the registered exchange and electric coefficient only."""
    g = pi/4
    d = index/72
    w = hypot(g, d)
    p = (g*sin(w)/w)**2
    r = d/g
    return p, 2*r*sqrt(1/p-r*r)


def identify(yes, radius):
    """Receive one transfer count. Never choose between opposite field signs."""
    if type(yes) is not int or not 0 <= yes <= N or not 0 < radius < 1:
        raise ValueError("Invalid transfer record")
    lo, hi = yes/N-radius, yes/N+radius
    # All higher integer indices have transfer at most p(5).
    if lo <= line(5)[0]+PAD:
        raise ValueError("Unresolved higher fields")
    candidates = [i for i in (1, 3) if lo-PAD <= line(i)[0] <= hi+PAD]
    if len(candidates) != 1:
        raise ValueError("No unique registered response")
    return candidates[0]


def branches(neighbours, root, other):
    """Find three possible colour holds, skipping the active edge entirely."""
    parents = {root: None}
    todo = deque([root])
    while todo:
        a = todo.popleft()
        for b in neighbours[a]:
            if b in parents or {a, b} == {root, other}:
                continue
            parents[b] = a
            todo.append(b)
            if b != other:
                yield b, parents


def holds(neighbours, a, b, f):
    """Route one current unit per held colour toward its designated end."""
    fixed, used = Counter(), {a, b}
    for owner, peer, number in ((a, b, f+3), (b, a, -f)):
        if not number:
            continue
        for site, parent in branches(neighbours, owner, peer):
            if site in used:
                continue
            used.add(site)
            while site != owner:
                u, v = site, parent[site]
                fixed[min(u, v), max(u, v)] += 1 if u < v else -1
                site = v
            number -= 1
            if number == 0:
                break
        if number:
            return None
    target = {i: 1 for i in used - {a, b}}
    # The double and the right-hand lower give the same cut.
    for left, right, cut in ((0, -3, f+3), (-3, 0, f)):
        net = Counter({a: cut, b: -cut})
        for (u, v), value in fixed.items():
            assert v in neighbours[u] and u in neighbours[v]
            net[u] += value
            net[v] -= value
        assert net == Counter(target | {a: left, b: right})
    return sorted(target)


def transfer(a, b, change, f):
    """Repeat the registered sharp outcome and ask for the opposite address."""
    initial = (5, 4) if change == -3 else (4, 5)
    s = Sector([(a, b)], {a: initial[0], b: initial[1]}, [f+3+change])
    assert len(s.words) == 2
    return float(abs(s.evolve(1)[1])**2)


def banks(links, events):
    neighbours = {}
    for a, b in sorted(links):
        neighbours.setdefault(a, []).append(b)
    rng = np.random.default_rng(SEED)
    for a, b, change in events:
        for f in FIELDS:
            sites = holds(neighbours, a, b, f)
            yes = None
            if sites is not None:
                p = transfer(a, b, change, f)
                yes = int(rng.binomial(N, round(p, 12)))
            yield a, b, change, f, sites, yes


def summarize(links, events):
    # Budget every proposed trial, including settings the boundary rejects.
    radius = sqrt(log(2*len(events)*len(FIELDS)/.01)/(2*N))+1e-10
    classes = {1: [], 3: []}
    rejected, digest, kept = [], sha256(), set()
    for a, b, change, f, sites, yes in banks(links, events):
        if sites is None:
            rejected.append([a, b, f])
            continue
        index = identify(yes, radius)
        assert index == abs(2*f+3)
        classes[index].append(yes)
        kept.add((a, b))
        digest.update(pack("<IIbbIIIQ", a, b, change, f, *sites, yes))
    return dict(
        trials=N, sampling_seed=SEED, radius=radius, distinct_sources=len(kept),
        banks_sha256=digest.hexdigest(), excluded=rejected,
        responses=[dict(index=j, copies=len(nums), least=min(nums), greatest=max(nums),
                        transfer=line(j)[0], inertia=line(j)[1]) for j, nums in classes.items()],
    )
