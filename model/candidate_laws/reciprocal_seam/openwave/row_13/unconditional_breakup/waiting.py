"""Exact delayed impulse response over the original launch, retaining its residual."""

from fractions import Fraction as F

import networkx as nx

from .branches import equal_exit, trace


def witnesses(g, m, r, sites, q, c, pinned, edge):
    edges = sorted(g.edges)
    sides = [[(j, int(x)) for j, x in enumerate(row) if x] for row in c.C]
    potentials = [sum(int(m.exact[i, j]) * x for i, x in zip(sites, q)) for j in g]
    grad = [F(potentials[a] - potentials[b], m.den) for a, b in edges]

    def plans(v, e, b, prior, path, waits, depth):
        i0 = 0 if not path else 1
        es, bs = list(e), list(b)
        candidates = []
        for wait in range(1 if not path else 33):
            if wait:
                cte = [0] * len(bs)
                for h, x in enumerate(es):
                    for j, sign in sides[h]:
                        cte[j] += sign * x
                bs = [u - w / (3 * t) for u, w, t in zip(bs, cte, c.area)]
                es = [
                    x + sum((sign * bs[j] for j, sign in ends), F()) / 3
                    for x, ends in zip(es, sides)
                ]
            if wait < i0:
                continue
            for z, (a, b) in enumerate(edges):
                if not path and (a, b) != edge:
                    continue
                if pinned and sites[-1] in (a, b):
                    continue
                occ = dict(zip(v, q))
                d = occ.get(b, 0) - occ.get(a, 0)
                if d == 0:
                    continue
                price = (
                    d * d
                    + 2
                    * d
                    * (
                        grad[z]
                        + es[z]
                        - sum((sign * bs[j] for j, sign in sides[z]), F()) / 6
                    )
                ) / 18
                total = prior[-1] + price + abs(d) * r / 9
                if total > 0:
                    continue
                new = [a if k == b else b if k == a else k for k in v]
                if not nx.is_connected(g.subgraph(new[:9])):
                    tail = []
                else:
                    tail = equal_exit(g, edges, new, q, pinned).get("steps")
                if tail is not None:
                    full = path + [(a, b)] + tail
                    end, _ = trace(sites, q, full, g)
                    return dict(
                        steps=full,
                        final=end,
                        upper=list(map(str, prior[1:] + [total] * (1 + len(tail)))),
                        waits=waits + [wait] + [0] * len(tail),
                    )
                if depth > 1:
                    after = es.copy()
                    after[z] += d
                    candidates.append(
                        (
                            new,
                            after,
                            list(bs),
                            prior + [total],
                            path + [(a, b)],
                            waits + [wait],
                        )
                    )
        for p in candidates:
            ans = plans(*p, depth - 1)
            if ans is not None:
                return ans
        return None

    zero = ([F()] * len(edges), [F()] * len(c.area))
    for depth in (2, 3):
        found = plans(sites, *zero, [F()], [], [], depth)
        if found is not None:
            return found
    return None
