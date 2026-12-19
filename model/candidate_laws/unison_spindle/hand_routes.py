"""What can couple to hands in the delivered Spindle histories?"""
from dataclasses import dataclass
import json

import numpy as np

from ..unison_loom import charge_choice, reader
from . import charged_flight as cf, clock


@dataclass
class Routes:
    pairs: np.ndarray
    passages: list
    routes: list
    resets: int

    def rows(self, write):
        """One signed edge row for every transported hand ending at this write."""
        paths = self.routes[write]
        t = np.zeros((len(paths), len(self.pairs)), np.int8)
        for i, (_, steps) in enumerate(paths):
            for edge, sign in steps:
                t[i, edge] = sign
        return t


def trace(info, signs):
    """The output of each hand measurement is hidden. Retain its address."""
    mesh = reader.layout(info)
    words = clock.sphere._codes(info).reshape(mesh.n, -1, 3).astype(int)
    a, b = mesh.pair.T
    left, right = mesh.slot.T
    if sorted(np.concatenate(mesh.visits)) != list(range(len(a))):
        raise ValueError("need one appointment per seam")
    if not np.array_equal((words//27 != words//3 % 3).any(axis=2).T, signs != 0):
        raise ValueError("unmatched hand trigger")
    passes, routes = [], []
    for t, bit in enumerate(signs):
        v = words[a, t, left]
        w = words[b, t, right]
        changed = v//27 != v//3 % 3
        odd = (v//27 + v//9 % 3) % 2 == 1
        swap = changed & odd
        if not (np.array_equal(v//27, w//9 % 3) and np.array_equal(w//27, v//9 % 3)
                and np.array_equal(v//3 % 3, w % 3) and np.array_equal(w//3 % 3, v % 3)):
            raise ValueError("unmatched partner")
        paths = [[] for _ in range(mesh.n)]
        for batch in mesh.visits:
            for e in batch[swap[batch]]:
                i, j = mesh.pair[e]
                paths[i].append((int(e), 1))
                paths[j].append((int(e), -1))
                paths[i], paths[j] = paths[j], paths[i]
        end = [(h, p) for h, p in enumerate(paths) if p]
        if any(not bit[h] for h, _ in end) or sum(len(p) for _, p in end) != 2*swap.sum():
            raise ValueError("hand carried beyond the write")
        passes.append(int(swap.sum()))
        routes.append(end)
    return Routes(mesh.pair, passes, routes, int(np.count_nonzero(signs)))


def coverage(histories, lag=0):
    """Construct an elimination certificate using only integer incidence."""
    if lag < 0:
        raise ValueError("responses start at a nonnegative lag")
    pairs = next(iter(histories.values())).pairs
    available = []
    traversed = set()
    for key, r in histories.items():
        if not np.array_equal(pairs, r.pairs):
            raise ValueError("different edge addresses")
        for t, rows in enumerate(r.routes[:max(0, len(r.routes)-lag)]):
            for h, path in rows:
                indices = {e for e, _ in path}
                available.append((indices, key, t+1, h, path))
                traversed.update(indices)
    proof, layers = {}, []
    while True:
        extra = {}
        for indices, key, t, h, path in available:
            todo = indices.difference(proof)
            if len(todo) == 1:
                extra.setdefault(next(iter(todo)), (key, t, h, path))
        if not extra:
            break
        proof.update(extra)
        layers.append(len(extra))
    return dict(edges=len(pairs), missed=sorted(set(range(len(pairs)))-traversed),
                layers=layers, unresolved=sorted(traversed-proof.keys()), witnesses=proof)


def history(key):
    info, tape, signs = cf.delivery(key)
    other, second, outcomes, _ = charge_choice.booking(key)
    if (info != other or not np.array_equal(signs != 0, outcomes != 0)
            or any(not np.array_equal(tape[n], second[n]) for n in ("lo", "hi", "close", "rate"))):
        raise ValueError("different Loom path or analogue reports")
    return trace(info, signs)


def cycle(pairs, edges):
    """Return the first closed walk in the unused contacts, or the empty list."""
    forest = {}
    for e in edges:
        a, b = map(int, pairs[e])
        todo = [(a, None, [a])]
        while todo:
            u, before, prefix = todo.pop()
            if u == b:
                return prefix+[a]
            todo.extend((v, u, prefix+[v]) for v in forest.get(u, []) if v != before)
        forest.setdefault(a, []).append(b)
        forest.setdefault(b, []).append(a)
    return []


def endpoint(items, circulating):
    pairs = next(iter(items.values())).pairs

    def missing(lag):
        cut = coverage(items, lag)
        if cut["unresolved"]:
            raise ArithmeticError("elimination inconclusive")
        return cycle(pairs, cut["missed"]) if circulating else cut["missed"]

    lo, hi = -1, max(len(a.routes) for a in items.values())
    if not missing(hi):
        raise ValueError("empty response class")
    while hi-lo > 1:
        mid = (lo+hi)//2
        if missing(mid):
            hi = mid
        else:
            lo = mid
    return dict(last_full=None if lo < 0 else lo, first_blind=hi, witness=missing(hi))


def report():
    result = {}
    for level in ("L1", "L2"):
        items = {k:history(k) for k in cf.bookings() if k.startswith(level)}
        bound = coverage(items)
        witnesses = bound.pop("witnesses")
        counts = {k:dict(exchanges=sum(a.passages), signs=a.resets,
                         carried=sum(map(len, a.routes)),
                         longest=max(len(p) for row in a.routes for _, p in row))
                  for k, a in items.items()}
        result[level] = dict(**bound, counts=counts, example=witnesses[0])
        result[level].update(arbitrary=endpoint(items, False), circulation=endpoint(items, True))
    return result


if __name__ == "__main__":
    print(json.dumps(report(), indent=2))
