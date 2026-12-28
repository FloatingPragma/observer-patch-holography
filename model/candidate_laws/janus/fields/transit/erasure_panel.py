"""Cross-check full settlements and withhold the planned symbol pairs."""
from collections import Counter
import json
import sys

from .erasure import MASK, checked, choose, contacts, odd
from .experiment import release


def panel(root, level):
    n = 20*4**level
    graph = contacts(n)
    first = (53600000, 53700000)[level]
    edge = ((5, 7), (0, 4))[level]
    count = 256
    tags, _, digest, copies, _ = release(root, level, first, count)
    choices = Counter()
    resolved = complete = 0
    for sent, heard in zip(tags, copies, strict=True):
        pairs = []
        for i in range(n):
            start = 3*i
            a = tuple(sent[start:start+3, 0].tolist())
            b = tuple(row[-1][0] for row in heard[start:start+3])
            pairs.append((odd(a), odd(b)))
        checked(graph, pairs, MASK[n], edge)
        sides = list(map(choose, pairs))
        choices.update(sides)
        resolved += sum(a != 3 for a, _ in pairs)
        complete += sum(all(sides[k] != 3 for k in [i, *row]) for i, row in enumerate(graph))
    return dict(n=n, first=first, count=count, digest=digest, missing=MASK[n],
                predicted=len(MASK[n])*count, reversed=edge, first_triple=resolved,
                slots_then_unresolved=[choices[i] for i in range(4)], stars=complete)


if __name__ == "__main__":
    for level in (0, 1):
        print(json.dumps(panel(sys.argv[1], level), separators=(",", ":")))
