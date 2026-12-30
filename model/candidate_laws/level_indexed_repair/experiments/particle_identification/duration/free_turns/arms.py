"""Specify disjoint issue trees and a separately nested comparison arm."""

from collections import defaultdict
from itertools import product

N, K, B, Z, X, Y = 32674335, 32674328, 32674330, 32674332, 32674323, 32674309


def trees(doors, u, parent, depth, avoid):
    """Preorder edges (child, parent). The last local issue repays the parent."""
    if not depth or u in avoid:
        return
    root = ((u, parent),)
    yield root
    near = doors[u]
    i = near.index(parent)
    for last in trees(doors, near[i-1], u, depth-1, avoid | {u}):
        yield root + last
        for first in trees(doors, near[i-2], u, depth-1, avoid | {u} | dict(last).keys()):
            yield root + first + last


def menu(doors):
    left = trees(doors, K, N, 3, {Z, N, X, Y, B})
    right = trees(doors, B, N, 3, {Z, N, X, Y, K})
    panel = [((N, Z),) + a + b for a, b in product(left, right)
             if not dict(a).keys() & dict(b).keys()]
    avoid = {Z, Y}.union(*(dict(t) for t in panel))
    choices = {frozenset(t): t for t in trees(doors, X, Z, 6, avoid)}
    longest = max(choices.values(), key=len)
    ladder = {}
    while longest:
        ladder[len(longest)] = longest
        if len(longest) == 1:
            break
        longest = next(choices[frozenset(longest) - {edge}] for edge in longest
                       if frozenset(longest) - {edge} in choices)
    assert len(panel) == len(set(panel)) == 145 and len(ladder) == 19
    return panel, ladder


def stars(doors, panel, ladder):
    """Tie adjacent used links. A trivalent station can compare any two."""
    adj = defaultdict(set)
    for tree in [*panel, ladder[15]]:
        for u, v in tree:
            adj[u].add(v)
            adj[v].add(u)
    for u in sorted(adj):
        for i, v in enumerate(doors[u]):
            w = doors[u][(i+1) % 3]
            if {v, w} <= adj[u]:
                yield u, v, w


def settings(tree):
    children = defaultdict(list)
    for u, parent in tree:
        children[parent].append(u)
    return {u: children[u][0] if children[u] else parent for u, parent in tree}
