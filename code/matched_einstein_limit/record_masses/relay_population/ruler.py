"""Range both exterior stars without giving the receivers any source frequencies."""

from fractions import Fraction as Q
from itertools import permutations, product
from math import log, sqrt

import numpy as np
from scipy.sparse.csgraph import shortest_path

from model.executable_model import federation
from model.experiments.interval_echo_shell_flux.product_address.green_response.material_recoil.overlap_source.native_boundary.stock.aperture import (
    collective_geometry as geometry,
    collective_relay_lab as relay,
)
from .material import CHAINS, source


def topology(archive):
    board = federation(1)
    layout = source.packing(board, archive["mode"], CHAINS)
    assert [owners for owners, _ in layout] == [
        tuple(p) for p in archive["source_owner_paths"]
    ]
    sites = archive["cycle"]
    x, v = archive["start"], archive["probe"]
    s = geometry.survey(board, layout, False)
    selected, whole, chains, stops = relay.enroll(
        board, s, sites, sites.index(x), archive["blank_detour"]
    )
    assert (x, v, archive["range_target"], archive["center"]) == stops
    assert chains == archive["transmitting_sources"]
    endpoints = (
        [(x, v)]
        + [(v, int(k)) for k in board.neighbours[x]]
        + [(x, int(k)) for k in board.neighbours[v]]
    )
    # Keep the best blank count for each paid subset for every possible
    # traversal order. Positive lengths imply a fastest simple path exists.
    distances = shortest_path(selected.blank, directed=False, unweighted=True)
    edges = dict(zip(chains, selected.contacts, strict=True))
    paths = []
    for u, w in endpoints:
        if not np.isfinite(distances[u, w]):
            raise ValueError(
                "The registered endpoint pair has no all-blank reference path"
            )
        blank = int(distances[u, w])
        best = {(): blank}
        for size in range(1, len(edges) + 1):
            for order in permutations(edges, size):
                subset = tuple(sorted(order))
                for reverse in product((0, 1), repeat=size):
                    last = u
                    length = 0
                    for index, side in zip(order, reverse, strict=True):
                        seam = edges[index]
                        length += distances[last, seam[side]]
                        last = seam[1 - side]
                    length += distances[last, w]
                    if length + size <= blank:
                        best[subset] = min(int(length), best.get(subset, blank))
        paths.append((u, w, sorted(best.items())))
    return paths, whole, chains


def release(ranges):
    chord = ranges[0]
    degree = len(ranges) - 1
    return (sum(d * d for d in ranges[1:]) - degree) / chord**2 - degree


def release_interval(ranges):
    lo, hi = zip(*ranges, strict=True)
    degree = len(ranges) - 1
    return [
        (sum(d * d for d in lo[1:]) - degree) / hi[0] ** 2 - degree,
        (sum(d * d for d in hi[1:]) - degree) / lo[0] ** 2 - degree,
    ]


def predict(paths, rates):
    out = []
    for _, _, options in paths:
        lower = [blank + sum(1 / rates[i][1] for i in mask) for mask, blank in options]
        upper = [blank + sum(1 / rates[i][0] for i in mask) for mask, blank in options]
        out.append([min(lower), min(upper)])
    return release_interval(out)


def exact_tide(paths, rates):
    ranges = [
        min(Q(blank) + sum(1 / rates[i] for i in mask) for mask, blank in options)
        for _, _, options in paths
    ]
    return release(ranges)


def unrestricted(paths, whole, fastest_paid):
    """Sandwich every route between the fastest allowed and all-blank networks."""
    starts = sorted({u for u, _, _ in paths})
    cheap = whole.blank.astype(float).tolil()
    for u, v in whole.contacts:
        cheap[u, v] = cheap[v, u] = fastest_paid
    lo = shortest_path(cheap.tocsr(), directed=False, indices=starts)
    hi = shortest_path(whole.blank, directed=False, indices=starts, unweighted=True)
    intervals = [(lo[starts.index(u), v], hi[starts.index(u), v]) for u, v, _ in paths]
    if any(lower != upper or upper != int(upper) for lower, upper in intervals):
        raise ValueError("Unrestricted distances require resolving active routes")
    lengths = [int(h) for _, h in intervals]
    return dict(
        paid_minimum=fastest_paid,
        ranges=lengths,
        release=str(release([Q(d) for d in lengths])),
    )


def observe(paths, rates, seed, global_legs):
    # The cap is part of the estimator, not a limit on simulated attempts.
    # A union over all possible binomial sample lengths through the cap makes
    # Hoeffding valid at the random waiting time for the last success.
    n = 2**32
    cap = 32 * n
    rng = np.random.default_rng(seed)
    distance_bounds, counts = [], []
    for u, v, options in paths:
        alternatives = []
        for mask, blank in options:
            lo = hi = float(blank)
            bank = []
            for i in mask:
                failures = int(rng.negative_binomial(n, float(rates[i])))
                trials = n + failures
                if trials > cap:
                    raise ArithmeticError("Unbounded waiting-time bank")
                error = sqrt(log(2 * global_legs * cap / 0.01) / (2 * trials))
                rate = n / trials
                lo += 1 / (rate + error)
                hi += 1 / (rate - error)
                bank.append([i, failures])
            counts.append(dict(start=u, end=v, blank=blank, paid_legs=bank))
            alternatives.append((lo, hi))
        distance_bounds.append(
            [min(z[0] for z in alternatives), min(z[1] for z in alternatives)]
        )
    return dict(
        completed_per_route=n,
        seed=seed,
        ranges=distance_bounds,
        release_interval=release_interval(distance_bounds),
        routes=counts,
    )
