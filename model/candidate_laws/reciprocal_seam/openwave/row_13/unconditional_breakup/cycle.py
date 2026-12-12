"""All-wait interference bound when the first admissible move is reversible."""

from fractions import Fraction as F
from math import lcm

import numpy as np

from .branches import bounds, equal_exit, require

ALLOWANCE = F(1, 10**6)
RADIUS = F(1, 200)
ENTRY = (9, 37)


def projector_bounds(calendar, edges):
    """Bound sum of absolute entries of nonzero spectral projectors."""
    c = calendar
    scale = lcm(*(x.numerator for x in c.area))
    H = (c.C.astype(object) * [int(scale / x) for x in c.area]) @ c.C.T
    require(np.array_equal(H.T, H) and c.rank == 26, "mode count")
    values, vectors = np.linalg.eigh(np.array(H, dtype=float) / scale)
    power = 10**10
    eigen = [int(round(x * power)) for x in values[-26:]]
    require(
        eigen[0] > power
        and eigen[-1] < 9 * power
        and all(25 * (b - a) > power for a, b in zip(eigen, eigen[1:])),
        "separated frequencies",
    )
    # Every trial determines an eigenvalue within 1e-7, all 26 distinct.
    # Every other eigenvalue is over 1/26 away from that trial value.
    z = edges.index(ENTRY)
    upper = [F() for _ in edges]
    for ev, trial in zip(eigen, vectors[:, -26:].T):
        v = np.array([int(round(x * power)) for x in trial], dtype=object)
        n = v @ v
        residual = power * (H @ v) - (scale * ev) * v
        require(
            n > 0 and (residual @ residual) * 10**14 < n * (scale * power) ** 2,
            "isolated eigenvector",
        )
        for k, t in enumerate(v):
            upper[k] += F(abs(v[z] * t), n) + F(1, 100000)
    # Round outwards for platform-independent reporting.
    return {edge: F(-(-x * 10**6 // 1), 10**6) for x, edge in zip(upper, edges)}


def closed_cycle(g, m, sites, q, c, r):
    """Check all exits except cycling through 9–37, with the probe mobile."""
    require(r * r + 18 * ALLOWANCE < RADIUS**2, "residual at return")
    edges = sorted(g.edges)
    a, prices = bounds(g, m, sites, q, RADIUS)
    require((a[9], a[37]) == (1, 0), "initial entry")
    lo, hi = prices[ENTRY]
    other = min(x for e, (x, y) in prices.items() if e != ENTRY and (x, y) != (0, 0))
    require(hi < 0 and lo + other > RADIUS**2 / 18, "other opening")
    new = [37 if x == 9 else 9 if x == 37 else x for x in sites]
    for addresses, station in ((sites, 37), (new, 9)):
        occ = dict(zip(addresses, q))
        require(
            all(occ.get(u, 0) != 0 for u in g[station]), "upper moved without field"
        )
        require("steps" not in equal_exit(g, edges, addresses, q, False), "free exit")
    caps = projector_bounds(c, edges)
    b, after = bounds(g, m, new, q, RADIUS)
    limits = []
    for edge, (x, y) in after.items():
        if edge == ENTRY or (x, y) == (0, 0):
            continue
        d = abs(b[edge[0]] - b[edge[1]])
        cost = x - d * caps[edge] / 9
        # If the inverse is simultaneous, the inverse alone restores
        # the original divergence and costs at least its gradient floor.
        require(cost > RADIUS**2 / 18 and lo + cost > RADIUS**2 / 18, "leakage")
        limits.append(
            dict(
                edge=edge,
                spectral_upper=str(caps[edge]),
                increment_lower=str(cost),
                total_lower=str(lo + cost),
            )
        )
    return dict(
        first=ENTRY,
        entry_lower=str(lo),
        other_first_lower=str(other),
        residual_radius=str(RADIUS),
        nonreturn_exits=limits,
    )
