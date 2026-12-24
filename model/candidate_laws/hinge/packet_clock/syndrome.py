"""Identify the empty repair or two failed corner votes from a damaged fourth exchange."""

from collections import deque
from hashlib import sha256
import json

import numpy as np

from .. import law
from ..reversal_readout import incident_counts
from ..screen import Screen


def edges(s):
    out = {}
    for h, k in zip(*s.sides(), strict=True):
        u, v = s.homes[h, [k, (k + 1) % 3]]
        out[tuple(sorted((int(u), int(v))))] = (int(h), int(k))
    return out


def flip(s, table, slots, path):
    op = table.copy()
    for side in path:
        h, k = slots[side]
        op[h, k] *= -1
        op[s.across[h, k], s.back[h, k]] *= -1
    return op


def paths(n, sides):
    """Shortest paths in the supplied graph. Ties use sorted neighbours."""
    links = [[] for _ in range(n)]
    for a, b in sides:
        links[a].append(b)
        links[b].append(a)
    out = {(): ()}
    for a in range(n):
        found = {a: ()}
        todo = deque([a])
        while todo:
            u = todo.popleft()
            for v in sorted(links[u]):
                if v not in found:
                    found[v] = found[u] + (tuple(sorted((u, v))),)
                    todo.append(v)
        for b in range(a + 1, n):
            out[a, b] = found[b]
    return out


def dictionary(s, slots, tree):
    """Use only the supplied connections and tree. No simulated reports."""
    routes = paths(s.n_corners, tree)
    result = {}
    for pair, path in routes.items():
        w = bytearray(s.n_homes)
        for side in path:
            h, k = slots[side]
            w[h] += 1
            w[s.across[h, k]] += 1
        result[pair] = bytes(w)
    return routes, result


def without(w, i):
    return w[:i] + w[i + 1 :]


def trials(code, words):
    """Mask a word before lookup. Fail even on an unused ambiguity."""
    count = 0
    for i in range(len(code[()])):
        lookup = {without(w, i): pair for pair, w in code.items()}
        if len(lookup) != len(code):
            raise ValueError("Nonunique after erasure")
        for actual, raw in words.items():
            kept = np.delete(raw, i)
            seen = incident_counts(kept, 4).astype(np.uint8).tobytes()
            if lookup.get(seen) != actual:
                raise ValueError("Wrong vote locations")
            count += 1
    return count


def release(s, op, root, digest, steps=4):
    signs, _, counts = law.settle_one_by_one(s, op, root=root)
    check, _, start = law.settle(s, op, root=root)
    if not np.array_equal(signs, check) or not np.array_equal(counts, start):
        raise ValueError("Repair replay")
    wiring = law.wiring(s, signs)
    words = law.start(s, counts).ravel().tolist()
    other = law.start(s, start).astype(object)
    book = []
    for _ in range(steps):
        words = law.step_one_by_one(*wiring, words)
        other = law.step(s, check, other)
        if words != other.ravel().tolist():
            raise ValueError("Wave replay")
        book.append(words)
    digest.update(json.dumps(book, separators=(",", ":")).encode())
    return np.array(book, dtype=object if steps > 4 else np.int64).reshape(steps, -1, 3)


def run(level, root, seed):
    s = Screen(level)
    slots = edges(s)
    parent, _ = law.tree(s, root=root)
    tree = {tuple(sorted((u, int(v)))) for u, v in enumerate(parent) if v >= 0}
    routes, code = dictionary(s, slots, tree)
    digest = sha256()
    pilot = release(s, law.opening(s, seed), root, digest)
    base = -np.sign(pilot[0]).astype(np.int8)
    words = {}
    deliveries = {}
    sides = 0
    for pair, path in paths(s.n_corners, slots).items():
        op = flip(s, base, slots, path)
        if tuple(np.flatnonzero(law.votes(s, op) < 0)) != pair:
            raise ValueError("Preparation")
        b = release(s, op, root, digest)
        words[pair] = b[3, :, 0] % 4
        if pair in slots:
            sides += 1
            deliveries[pair] = -np.sign(b[0]).astype(np.int8)
    cases = trials(code, words)
    # Use a fixed missing home for the separate sign reconstruction.
    remove = 0
    decoder = {without(w, remove): pair for pair, w in code.items()}
    restored = 0
    for pair, received in deliveries.items():
        observed = incident_counts(words[pair][1:], 4).astype(np.uint8).tobytes()
        fault = decoder[observed]
        # The other endpoints give the three missing signs.
        signs = received.copy()
        signs[remove] = 0
        signs[remove] = -signs[s.across[remove], s.back[remove]]
        same = np.array_equal(signs, base)
        if same != (pair in tree):
            raise ValueError("Unexpected settlement")
        restored += int(same)
        original = flip(s, signs, slots, (*routes[fault], fault))
        if not np.array_equal(original, base):
            raise ValueError("Failed to reconstruct the earlier signs")
    return dict(
        level=level,
        root=root,
        seed=seed,
        sha256=digest.hexdigest(),
        messages=len(words),
        single_erasures=cases,
        edges=sides,
        restored=restored,
        reconstructed=len(deliveries),
    )


if __name__ == "__main__":
    print(json.dumps([run(0, 0, 14130262), run(1, 12, 14130263)], indent=2))
