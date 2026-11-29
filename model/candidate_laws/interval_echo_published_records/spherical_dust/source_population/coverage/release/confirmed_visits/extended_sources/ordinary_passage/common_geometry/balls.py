"""Fixed-volume balls inferred from ordinary reciprocal exchange links."""

from fractions import Fraction
from hashlib import sha256
from itertools import product
from math import prod

import numpy as np
from scipy import sparse
from scipy.sparse.csgraph import shortest_path

from model.executable_model import federation
from ..flight import layout

MASKS = tuple(product(range(2), repeat=2))


def maps(car, sites, observed=None):
    """Each reported open link has isolated crossing score one for both standards."""
    maps = []
    for i, mask in enumerate(MASKS):
        blocked = {tuple(sorted(e)) for e, bit in zip(sites, mask, strict=True) if bit}
        edges = (
            np.array([e for e in car.seams if tuple(sorted(e)) not in blocked])
            if observed is None
            else observed[i]
        )
        a, b = edges.T
        net = sparse.coo_matrix(
            (np.ones(2 * len(a)), (np.r_[a, b], np.r_[b, a])), shape=(car.n, car.n)
        ).tocsr()
        distances = shortest_path(net, directed=False, unweighted=True)
        assert np.isfinite(distances).all()
        maps.append((edges, distances.astype(int)))
    return maps


def curves(edges, distance, volumes, endpoints):
    """Numerator and denominator for the exact outer-shell hypergeometric average."""
    shell = np.bincount(distance)
    sizes = np.cumsum(shell)
    d = np.searchsorted(sizes, volumes)
    n, k = shell[d], volumes - (sizes[d] - shell[d])
    left, right = distance[edges].T
    lo, hi = np.minimum(left, right), np.maximum(left, right)
    assert np.max(hi - lo) <= 1
    inner = np.bincount(hi[hi > lo], minlength=len(shell))
    outer = np.bincount(lo[hi > lo], minlength=len(shell))
    side = np.bincount(lo[hi == lo], minlength=len(shell))
    other = np.maximum(1, n - 1)
    numerator = (inner[d] * (n - k) + outer[d] * k) * other + 2 * side[d] * k * (n - k)
    return numerator, n * other, d > max(distance[endpoints])


def individual_cut(edges, distance, volume):
    """Independent edge-wise check of the recorded witnesses, including tied endpoints."""
    radius = sorted(distance)[volume - 1]
    inside = int(np.count_nonzero(distance < radius))
    shell = int(np.count_nonzero(distance == radius))
    take = volume - inside
    prob = {-1: Fraction(1), 0: Fraction(take, shell), 1: Fraction(0)}
    total = Fraction(0)
    for a, b in edges:
        da, db = int(np.sign(distance[a] - radius)), int(np.sign(distance[b] - radius))
        if da == db == 0:
            assert shell > 1
            total += Fraction(2 * take * (shell - take), shell * (shell - 1))
        else:
            total += prob[da] * (1 - prob[db]) + prob[db] * (1 - prob[da])
    return total


def survey(level, observed=None):
    car = federation(level)
    sites, _, _ = layout(car)
    board = maps(car, sites, observed)
    endpoints = np.array(sites).ravel()
    volumes = np.arange(1, car.n)
    digest = sha256()
    counts = {name: [0, 0, 0] for name in ("all", "at_most_half")}
    examples = {}
    for centre in range(car.n):
        tables = [curves(es, ds[centre], volumes, endpoints) for es, ds in board]
        eligible = np.logical_and.reduce([tab[2] for tab in tables])
        # Python integers keep the common-denominator comparison exact at every size.
        numer = np.array([t[0][eligible] for t in tables]).T.tolist()
        denom = np.array([t[1][eligible] for t in tables]).T.tolist()
        for volume, ns, ds in zip(
            volumes[eligible].tolist(), numer, denom, strict=True
        ):
            den = prod(ds)
            w = sum(
                sign * n * (den // d)
                for n, d, sign in zip(ns, ds, (1, -1, -1, 1), strict=True)
            )
            sign = (w > 0) - (w < 0)
            counts["all"][sign + 1] += 1
            small = 2 * volume <= car.n
            if small:
                counts["at_most_half"][sign + 1] += 1
            digest.update(f"{centre} {volume} {w}/{den}\n".encode())
            key = ("half" if small else "large") + ("_negative", "_zero", "_positive")[
                sign + 1
            ]
            if key in examples:
                continue
            area = [Fraction(n, d) for n, d in zip(ns, ds, strict=True)]
            for a, (es, ds_all) in zip(area, board, strict=True):
                assert a == individual_cut(es, ds_all[centre], volume)
            a, b = Fraction(307, 1024), Fraction(205, 1024)
            al, ar = (
                a * (area[2] - area[0]) + b * (area[3] - area[1]),
                a * (area[1] - area[0]) + b * (area[3] - area[2]),
            )
            examples[key] = dict(
                centre=centre,
                volume=volume,
                areas=list(map(str, area)),
                W=str(Fraction(w, den)),
                ordinary_left_dA=str(al),
                ordinary_right_dA=str(ar),
            )
    return dict(
        ports=car.n,
        contacts=[list(e) for e in sites],
        signs_in_order=["negative", "zero", "positive"],
        counts=counts,
        witnesses=examples,
        all_mixed_differences_sha256=digest.hexdigest(),
    )
