"""Minimality within direct extra disjoint pairs on fixed, unseen contacts."""

from collections import Counter
from itertools import combinations, product
from .audit import (
    EDGES,
    DIV,
    FACE,
    HOMES,
    HERE,
    P,
    W,
    flow,
    potentials,
    release,
    save,
    unstable,
)
from .scalar import measures


def search():
    hidden = [
        edge
        for edge in EDGES
        if set(edge).isdisjoint(W + P)
        and not any(set(edge) <= f and f & {4, 7} for f in HOMES)
    ]
    v = potentials(7, 17)
    counts = []
    examples = []
    for n in range(1, 5):
        count = Counter()
        for group in combinations(hidden, n):
            if len(set(sum(group, ()))) != 2 * n:
                continue
            count["supports"] += 1
            matched = {}
            for signs in product((-1, 1), repeat=n):
                h = flow(W) + sum(s * flow(e) for s, e in zip(signs, group))
                stage = h + flow(P)
                if unstable(h) or unstable(stage) != (0, 10):
                    continue
                cases = [h, stage, release(stage, 0), release(stage, 10)]
                if any(unstable(g) for g in cases[2:]):
                    continue
                count["eligible"] += 1
                target = sum(p * int(x) for p, x in zip(v, DIV @ h))
                fingerprint = tuple(
                    tuple(measures(int(g @ g), g @ FACE).values()) for g in cases
                )
                for prior, weight in matched.get(fingerprint, []):
                    if target * weight < 0:
                        count["reversals"] += 1
                        examples.append(
                            dict(
                                edges=group,
                                a=prior,
                                b=signs,
                                values=[str(weight), str(target)],
                            )
                        )
                matched.setdefault(fingerprint, []).append((signs, target))
        counts.append(count)
    assert [c["reversals"] > 0 for c in counts] == [False, False, False, True]
    return dict(hidden=hidden, counts=counts, examples=examples)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Use Python without -O")
    data = search()
    save(HERE / "explore.json", data)
    print(data)
