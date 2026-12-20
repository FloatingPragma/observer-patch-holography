"""Locate a live pair from order inversions at the next write, omitting remote words."""

from collections import Counter
from functools import cache
from itertools import combinations, product
import json

import numpy as np
from scipy.sparse import csr_matrix

from . import packet, read
from .mobile import WINDOWS, directions

H = packet.old.HOME


def hits(ranks, peers):
    """Both contacts would have priority zero if all three were single."""
    r = ranks[peers]
    triples = []
    for a, b in combinations(range(3), 2):
        for i in np.flatnonzero(r[:, a] < r[:, b]).tolist():
            triples.append(frozenset((i, int(peers[i, a]), int(peers[i, b]))))
    return triples


def covers(n, triples):
    if not triples:
        return set(combinations(range(n), 2))
    seen = set()
    for x in triples[0]:
        missed = [t for t in triples if x not in t]
        ys = frozenset.intersection(*missed) if missed else range(n)
        seen.update((min(x, y), max(x, y)) for y in ys if x != y)
    return seen


def routes(peers, local, q):
    """Possible ends of one sign. Allow either winner and ignore the other route."""
    need = {}
    if local is not None:
        for s, w in enumerate(local):
            w = int(w)
            i = int(peers[H, s])
            a, b, x, y = w // 27, w // 9 % 3, w // 3 % 3, w % 3
            if q + 1 in (a, b):
                if q + 1 not in (x, y):
                    raise ValueError("lost sign")
                need[s] = (H if a == q + 1 else i, H if x == q + 1 else i)
    required = sum(1 << s for s in need)

    @cache
    def walk(i, slot, passed):
        if slot == 3:
            return frozenset([i]) if passed == required else frozenset()
        j = int(peers[i, slot])
        other = int(np.flatnonzero(peers[j] == i).item())
        if local is not None and H in (i, j):
            s = slot if i == H else other
            if s not in need or need[s][0] != i:
                return frozenset()
            passed |= 1 << s
            if need[s][1] == i:
                return walk(i, slot + 1, passed)
            return walk(j, other + 1, passed)
        return walk(i, slot + 1, passed) | walk(j, other + 1, passed)

    return lambda x: walk(x, 0, 0)


def successors(states, allowed, peers, word):
    plus = routes(peers, word, 1)
    minus = plus if word is None else routes(peers, word, -1)
    out = {}
    for p, m in states:
        a, b = plus(p), minus(m)
        if len(a) * len(b) > len(allowed):
            ends = {(x, y) for x, y in allowed if x in a and y in b}
        else:
            ends = {z for z in product(a, b) if z in allowed}
        if ends:
            out[p, m] = ends
    return out


def filter_paths(candidates, peers, local):
    fwd = [candidates[0]]
    edges = []
    for i in range(len(candidates) - 1):
        next_step = successors(
            fwd[-1],
            candidates[i + 1],
            peers[i],
            None if local is None else local[i + 1],
        )
        if not next_step:
            raise ValueError("lost both routes")
        edges.append(next_step)
        fwd.append(set().union(*next_step.values()))
    both = fwd.copy()
    for t in reversed(range(len(edges))):
        both[t] = {z for z, r in edges[t].items() if not r.isdisjoint(both[t + 1])}
    return fwd, both


def locate(ranks, peers, local):
    # peers[0] is the order AFTER the first close.
    candidates = []
    oriented = []
    for row, word in zip(peers, local, strict=True):
        unsigned = covers(len(ranks), hits(ranks, row))
        options = unsigned | {(m, p) for p, m in unsigned}
        candidates.append(options)
        q = int(word[-1]) // 3 % 3 - 1
        oriented.append({(p, m) for p, m in options if (p == H) - (m == H) == q})
    early, late = filter_paths(candidates, peers, None)
    known, both = filter_paths(oriented, peers, local)
    return dict(
        inversions=candidates,
        forward=early,
        orders=late,
        local=oriented,
        local_forward=known,
        full=both,
    )


def summarize(rows):
    counts = [len(r) for r in rows]
    unique = [len({tuple(sorted(pair)) for pair in row}) == 1 for row in rows]
    return dict(
        unsigned=sum(unique),
        signed=counts.count(1),
        positive=sum(len({p for p, m in r}) == 1 for r in rows),
        negative=sum(len({m for p, m in r}) == 1 for r in rows),
        sizes={str(k): v for k, v in sorted(Counter(counts).items())},
    )


def estimates(rows, n):
    p = np.zeros((len(rows), n))
    for i, row in enumerate(rows):
        a, b = np.array(sorted(row)).T
        p[i] = (np.bincount(a, minlength=n) - np.bincount(b, minlength=n)) / len(row)
    return p


def compare(estimate, y, g, k, sparse):
    if len(estimate) < 2:
        return None
    surface = read.center(estimate @ g)
    chord = read.center(estimate @ k)
    measured = read.center(y)
    return dict(
        n=len(y),
        surface=read.fit(measured, surface, sparse),
        chord=read.fit(measured, chord, sparse),
        surface_given_chord=read.fit(measured, surface, sparse, chord),
        chord_given_surface=read.fit(measured, chord, sparse, surface),
    )


def evaluate(full, y, info):
    edge = packet.edges(info)
    lap, g = read.network(edge, len(info["neighbors"]))
    sparse = csr_matrix(lap)
    a, b = edge
    xyz = directions(info)[:, :3]
    h2 = np.sum((xyz[a] - xyz[b]) ** 2, axis=1).mean()
    k = (h2 + 2 - 2 * (xyz @ xyz.T)) ** -0.5
    pred = estimates(full, len(g))
    result = {}
    for start, end in WINDOWS:
        sl = slice(start - packet.FIRST, end - packet.FIRST)
        mask = np.array([len(r) == 1 for r in full[sl]])
        result[str(start)] = dict(
            guess=compare(pred[sl], y[sl], g, k, sparse),
            forced=compare(pred[sl][mask], y[sl][mask], g, k, sparse),
        )
    return result


def report():
    info, _ = packet.archive.inputs(packet.KEY)
    # Check custody first. The locator takes three arrays only.
    local, words, peers, _ = packet.old.load()
    first, last = packet.FIRST, packet.LAST
    ranks = np.asarray(info["ballots"])
    if sorted(ranks) != list(range(len(ranks))):
        raise ValueError("invalid ballots")
    rows = locate(ranks, peers[first:last], local["word"][first - 1 : last - 1])
    full = rows["full"]
    field = evaluate(full, packet.delivery(), info)
    # Only now compare with remote words.
    q = (words[first - 1 : last - 1, :, -1] // 3 % 3).astype(int) - 1
    for t, r in enumerate(full):
        (p,) = np.flatnonzero(q[t] == 1)
        (m,) = np.flatnonzero(q[t] == -1)
        for stage, sets in rows.items():
            if (p, m) not in sets[t]:
                raise ValueError(f"lost true pair at {t + first} in {stage}")
            if stage in ("inversions", "orders", "forward") and (m, p) not in sets[t]:
                raise ValueError("lost reversed pair")
    return dict(
        stages={k: summarize(v) for k, v in rows.items()},
        local_closes=(first + np.flatnonzero(q[:, H])).tolist(),
        first_ambiguous=next(
            ([i + first, sorted(z)] for i, z in enumerate(full) if len(z) > 1), None
        ),
        predictions=field,
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=1, allow_nan=False))
