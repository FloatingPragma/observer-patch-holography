"""How much traveller time could an exact interpretation of both clocks allow?"""

import json
from fractions import Fraction
from math import sqrt
import numpy as np
from .packet import load
from .. import certify


def bound(pf, sign, sharp):
    p, f = pf.T
    ids = np.flatnonzero(sign) if sharp else np.arange(len(sign))
    i, j = np.triu_indices(len(ids), 1)
    i, j = ids[i], ids[j]
    use = (p[i] > 0) & (f[j] <= len(sign))
    i, j = i[use], j[use]
    u = p[j] + 1 - p[i]
    v = f[j] - f[i] + 1
    gap = j - i
    if (u <= 0).any() or (v <= 0).any() or not len(gap):
        raise ValueError("unordered clock or no full brackets")
    best = min(
        range(len(i)), key=lambda k: Fraction(int(u[k] * v[k]), int(gap[k] ** 2))
    )
    # Extra coordinate slack e at each end of both optical brackets.
    slack = (np.sqrt((u - v) ** 2 + 4 * gap**2) - u - v) / 4

    def row(k):
        lo, hi = int(i[k]), int(j[k])
        return dict(
            writes=[lo + 1, hi + 1],
            signs=[int(sign[lo]), int(sign[hi])],
            bounds=pf[[lo, hi]].tolist(),
            upper_squared=int(u[k] * v[k]),
            ticks=hi - lo,
            upper_per_tick=sqrt(int(u[k] * v[k])) / (hi - lo),
            optical_slack=float(slack[k]),
        )

    return dict(
        pairs=len(i),
        strict=int(np.sum(u * v < gap**2)),
        ties=int(np.sum(u * v == gap**2)),
        tightest=row(best),
        largest_slack=row(int(np.argmax(slack))),
    )


def report():
    _, data = load()
    rev = certify.mates(data["labels"], data["words"], data["sign"])
    clocks = {h: [(s, h) for s in range(1, len(rev) + 1)] for h in (0, 1279)}
    graph = certify.successors(rev, clocks[0] + clocks[1279])
    out = []
    for a, b in ((0, 1279), (1279, 0)):
        pf = np.array([certify.boundaries(graph, e, clocks[a]) for e in clocks[b]], int)
        signs = data["sign"][:, b]
        out.append(
            dict(
                axis=a,
                traveller=b,
                intervals=pf.tolist(),
                all=bound(pf, signs, False),
                hands=bound(pf, signs, True),
            )
        )
    return out


if __name__ == "__main__":
    print(json.dumps(report(), indent=1))
