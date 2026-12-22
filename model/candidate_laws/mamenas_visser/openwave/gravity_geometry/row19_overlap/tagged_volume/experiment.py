"""Finite Gibbs encounter, material path and the two observer readouts."""

from collections import deque
import cmath
from fractions import Fraction
from functools import cache
from itertools import combinations
import math


WORDS = ((0, 1), (0, 2), (1, 1), (1, 2))
ARMS = ("low", "high")
SIGNS = (1, -1)
LABS = (19390171, 19390213)
N = 2**38
RANGE_N = 2**32
TIMEOUT = 32
TYPES = (
    "source",
    "public_sign",
    "unlabelled",
    "separate",
    "cross_only",
    "disabled",
    "tracial",
)


def source(arm):
    t = Fraction(-1 if arm == "low" else 1, 24)
    return tuple(Fraction(k, 9) + c * t for k, c in zip((4, 2, 2, 1), (1, -1, -1, 1)))


def conditional(arm, protocol):
    """Public source cohorts, probability and exact reduced-stock purity."""
    weights = source(arm)
    parts = []
    for k, (a, b) in enumerate(WORDS):
        for sign in SIGNS:
            same = a == b
            prob = weights[k] * (int(sign == 1) if same else Fraction(1, 2))
            if prob == 0:
                continue
            stock = [Fraction(0)] * 3
            if protocol == "separate":
                stock[b] = Fraction(1)
            else:
                stock[a] += Fraction(1, 2)
                stock[b] += Fraction(1, 2)
            key = (
                sign
                if protocol == "public_sign"
                else 0
                if protocol == "unlabelled"
                else k
            )
            parts.append((key, prob, stock))
    groups = []
    for key in dict.fromkeys(k for k, _, _ in parts):
        p = sum(p for k, p, _ in parts if k == key)
        rho = [sum(m * x[i] for k, m, x in parts if k == key) / p for i in range(3)]
        groups.append((key, p, sum(a * a for a in rho)))
    return groups


def setting(purity, protocol):
    warm = Fraction(0) if protocol == "tracial" else Fraction(1, 2)
    host_purity = (1 + 2 * warm**2) / 3
    if protocol == "cross_only":
        q = Fraction(1, 2)
    elif protocol == "disabled":
        q = Fraction(0)
    else:
        q = (1 - (1 - purity) * (1 - host_purity) / 4) / 2
    return float(warm), float(q)


def first_offer(purity, protocol):
    """AA, BB, actual retained AB sign and observed address, on the first host."""
    pol, _ = setting(purity, protocol)
    aa = (1 - float(purity)) / 2
    bb = (1 - (1 + 2 * pol**2) / 3) / 2
    return [
        pa * pb / 4
        for pa in (1 - aa, aa)
        for pb in (1 - bb, bb)
        for _ in SIGNS
        for _ in (0, 1)
    ]


def adjacent(n, edges):
    nb = [[] for _ in range(n)]
    for a, b in edges:
        nb[a].append(b)
        nb[b].append(a)
    return [sorted(row) for row in nb]


def distances(neighbors, x):
    dist = {x: 0}
    queue = deque([x])
    while queue:
        u = queue.popleft()
        for v in neighbors[u]:
            if v not in dist:
                dist[v] = 1 + dist[u]
                queue.append(v)
    return dist


def location(neighbors):
    initial, mobile = distances(neighbors, 0), distances(neighbors, 5)
    candidates = [x for x in initial if initial[x] == 1 + mobile[x]]
    far = max(initial[x] for x in candidates)
    paths = []
    for x in candidates:
        if initial[x] != far:
            continue
        left = distances(neighbors, x)
        path = [0, 5]
        while path[-1] != x:
            path.append(
                next(y for y in neighbors[path[-1]] if left[y] == left[path[-1]] - 1)
            )
        paths.append(path)
    path = min(paths)
    for hub, _ in enumerate(neighbors):
        for leaves in combinations(neighbors[hub], 3):
            if any(x // 12 != hub // 12 for x in leaves) and all(
                y not in neighbors[x] for x, y in combinations(leaves, 2)
            ):
                return path, [hub, *leaves]
    raise ValueError("No surveyed three-way fork")


def angle(u, v, theta):
    dot = sum(a * b for a, b in zip(u, v))
    cross2 = sum(a * a for a in u) * sum(b * b for b in v) - dot * dot
    return theta * math.sqrt(
        sum((a + b) ** 2 for a, b in zip(u, v)) / 8 + max(0, cross2) / 16
    )


@cache
def moment(phi, q, harmonic):
    # Stop at first measured move. A sign and a move are independent, even on a stay.
    z = (1 - q + q * cmath.exp(1j * harmonic * phi)) / 2
    return z * (1 - z**TIMEOUT) / (1 - z) / (1 - 2**-TIMEOUT)


def levels(c1, c2):
    u = (1 + 2 * c1) / 3
    u2 = 1 / 5 + 4 * c1 / 15 + 4 * (1 + c2) / 15
    return ((1 + 2 * u + u2) / 4, (1 - u2) / 2, (1 - 2 * u + u2) / 4)


def path_account(arm, protocol, phis, back):
    """Per original start. Assay one uniformly ticketed host, with both stocks and both signs kept."""
    d = len(phis)
    if not 0 <= back <= d:
        raise ValueError("Uncrossed return requested")
    complete = (1 - 2**-TIMEOUT) ** (d + back)
    pool = [0.0, 0.0, 0.0]
    for _, weight, purity in conditional(arm, protocol):
        pol, q = setting(purity, protocol)
        for i, p in enumerate(phis):
            passes = 2 if i >= d - back else 1
            moments = [((moment(p, q, k)) ** passes).real for k in (1, 2)]
            for j, s in enumerate(levels(*moments)):
                pool[j] += float(weight) * ((1 - pol) / 3 + pol * s) / d
    if not phis:
        # An untouched independently commissioned host at the starting address.
        pol, _ = setting(1, protocol)
        pool = [(1 - pol) / 3 + pol, (1 - pol) / 3, (1 - pol) / 3]
    return complete, pool


def deposit_table(complete, levels_):
    # Slot 0 is an address refusal. Afterwards both signs, all 4x4 source/sink
    # levels (including other-sector readings). Spectator levels enter as zeros.
    p = [1 - complete] + [0.0] * 32
    for si in range(2):
        for j in range(3):
            for k in range(3):
                if j == 0 and k == 0:
                    weight = levels_[0] if si == 0 else 0.0
                elif (j == 0) != (k == 0):
                    weight = levels_[max(j, k)] / 4
                else:
                    weight = 0.0
                p[1 + si * 16 + 4 * j + k] = complete * max(0, weight)
    return p


def mean_work(arm, protocol, phis, back):
    _, pops = path_account(arm, protocol, phis, back)
    pol, _ = setting(1, protocol)
    return len(phis) * (pops[1] + 2 * pops[2] - (1 - pol))


def kl_bound(k, n, alpha):
    """Inverted one-sided binomial Chernoff bounds, called with a simultaneous allocation."""
    p = k / n
    target = math.log(2 / alpha) / n

    def kl(q):
        if q <= 0 or q >= 1:
            return 0.0 if p == q else math.inf
        return (p * math.log(p / q) if p else 0) + (
            (1 - p) * math.log((1 - p) / (1 - q)) if p < 1 else 0
        )

    a, b = 0.0, p
    for _ in range(65):
        m = (a + b) / 2
        if kl(m) > target:
            a = m
        else:
            b = m
    lower = a
    a, b = p, 1.0
    for _ in range(65):
        m = (a + b) / 2
        if kl(m) > target:
            b = m
        else:
            a = m
    return lower, b
