"""Independent electrical measurements before steering and at the next opening."""

from collections import defaultdict
from hashlib import sha256
from itertools import combinations
import json

import numpy as np
from scipy.stats import norm

from . import odds
from .read import HERE, SEEDS


def geometry():
    owners = defaultdict(list)
    faces = np.load(HERE / "faces.npy", allow_pickle=False)
    for k, row in enumerate(faces):
        for side in combinations(sorted(row.tolist()), 2):
            owners[side].append(k)
    edges = sorted(owners)
    return np.bincount(faces.ravel()), edges, [owners[e] for e in edges]


def table(seed, degree, edges, homes, z):
    d = odds.load(seed)
    trip = d["actual"]
    opposed = trip * d["gradient"] < 0
    early = late = 0
    rows = []
    for k in np.flatnonzero(opposed):
        a, b = int(d["a"][k]), int(d["b"][k])
        (common,) = set(edges[a]) & set(edges[b])
        rest = set(edges[a]) ^ set(edges[b])
        # In a home-outward orientation the two incidences at their
        # common corner have opposite signs. Subtraction doubles it.
        weight = (4 / degree[common]) ** 2 + sum((2 / degree[i]) ** 2 for i in rest)
        se = float(np.sqrt(6 + (39 / 25) * weight))
        s = int(trip[k])
        before = float(s * (d["y"][k] + d["kick"][k]))
        after = float(s * d["next"][k])
        first = before - z * se
        second = after - z * np.sqrt(6)
        early += int(first > 0)
        late += int(second > 0)
        if min(first, second) <= 0:
            continue
        home = int(d["i"][k])
        move, other = (a, b) if s == 1 else (b, a)
        gap = float(s * d["close"][k])
        rows.append(
            dict(
                label=int(d["t"][k]),
                home=home,
                charge=int(d["q"][k]),
                edge=move,
                recipient=sum(homes[move]) - home,
                other=other,
                alternative=sum(homes[other]) - home,
                current=int(d["f"][k]),
                accumulated=int(d["J"][k]),
                gradient=float(s * d["gradient"][k]),
                gap=gap,
                earlier=before,
                se=se,
                lower_before=first,
                next=after,
                lower_after=float(second),
                log_odds_floor=float(max(first, second) * gap / 3),
            )
        )
    return dict(
        moves=int(np.count_nonzero(trip)),
        opposed=int(opposed.sum()),
        earlier=early,
        following=late,
        both=len(rows),
        records=rows,
    )


def run():
    z = float(norm.isf(0.01 / 10000))
    g = geometry()
    result = {key: table(key, *g, z) for key in SEEDS}
    assert sum(r["moves"] for r in result.values()) * 2 + 480 <= 10000
    return dict(
        plan=sha256((HERE / "BEFORE_PLAN.md").read_bytes()).hexdigest(),
        exits=sha256((HERE / "exits.json").read_bytes()).hexdigest(),
        cutoff=z,
        histories=result,
    )


if __name__ == "__main__":
    print(json.dumps(run(), indent=1, allow_nan=False))
