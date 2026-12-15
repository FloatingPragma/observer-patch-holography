"""Enumerate the return phases from the actual edge paths in twentieths of a turn."""

from collections import Counter

from ..port_crossings import certificate, transport

IDENTITY = transport.IDENTITY, (0,)*12


def compose(left, right):
    p, x = left
    q, y = right
    return (tuple(p[j] for j in q),
            tuple((x[j]+r) % 20 for j, r in zip(q, y, strict=True)))


def generators(charge):
    z = certificate.units()
    return [(p, tuple(u*charge % 20 for u in certificate.phases(z, p)))
            for f in transport.frames() for p in f]


def closure(gates):
    words = {IDENTITY: 0}
    queue = [IDENTITY]
    for g in queue:
        for h in gates:
            u = compose(g, h)
            if u not in words:
                words[u] = words[g]+1
                queue.append(u)
                if len(queue) > 240:
                    raise ValueError("Exceeded the proposed finite group")
    return words


def returns(g):
    x = IDENTITY
    for n in range(1, 6):
        x = compose(g, x)
        if x[0] == transport.IDENTITY:
            if len(set(x[1])) != 1:
                raise ValueError("Phase depends on the address")
            return n, x[1][0]
    raise ValueError("No short return")


def census(charge):
    direct = generators(charge)
    pairs = {compose(p, q) for p in direct for q in direct}
    result = {}
    for key, gates in (("all", direct), ("paired", sorted(pairs))):
        group = closure(gates)
        powers = Counter(map(returns, group))
        result[key] = dict(size=len(group), bearings=len({p for p, _ in group}),
                           longest=max(group.values()),
                           powers=[[n, u, k] for (n, u), k in sorted(powers.items())])
    return result
