"""A sharp charge reads a gap and curvature on the same staggered Level 1 tree."""

from itertools import pairwise, product
from math import acos, asin, cos, pi, sin, sqrt

import networkx as nx
import numpy as np
from scipy.linalg import expm

from ...dynamics import Sector
from ...research.free_records.box import cli
from .apparatus import wiring
from .guide import bounds
from .pair import TRIALS, sample

PATH = (0, 4, 7, 6, 9, 37, 78, 79, 76, 58, 41, 43, 40, 44, 48, 52,
        55, 53, 73, 75, 74, 33, 35, 32, 14)
START, CUT, STOP = 12, 8, 5
SEED = 2026121340
STOPS = tuple(range(1, 13))


def book(links, f):
    """Route the fixed exterior through a spanning forest outside the active path."""
    graph = nx.Graph()
    graph.add_edges_from(sorted(links))
    edges = list(pairwise(PATH))
    graph.remove_edges_from(edges)
    order = sorted(edges, key=links.__getitem__)
    flux = {e: (f if j % 2 == 0 else -3-f) + 3*(j < START) for j, e in enumerate(edges)}
    labels = {a: 5 if a == PATH[START] else 0 for a in PATH}
    s = Sector(order, labels, [flux[e] for e in order])
    colours = {1: 1, 2: 1, 3: 1}
    assert set(PATH).isdisjoint(colours)
    residual = dict.fromkeys(graph, 0) | colours | {PATH[START]: -3}
    for (a, b), e in flux.items():
        residual[a] -= e
        residual[b] += e
    outside = {}
    for component in nx.connected_components(graph):
        root = min(component)
        for a, b in reversed(list(nx.bfs_edges(graph, root, sort_neighbors=sorted))):
            if residual[b]:
                outside[b, a] = residual[b]
            residual[a] += residual[b]
        assert residual[root] == 0
    positions = []
    for word, fields in zip(s.words, s.fluxes, strict=True):
        holder = s.owners[word.index(5)]
        positions.append(PATH.index(holder))
        net = dict.fromkeys(graph, 0)
        for (a, b), e in (outside | dict(zip(order, fields, strict=True))).items():
            assert links[a, b] == links[b, a] > 0
            net[a] += e
            net[b] -= e
        assert {k: v for k, v in net.items() if v} == colours | {holder: -3}
    return s, np.array(positions), sorted([a, b, e] for (a, b), e in outside.items())


def flight(s, positions):
    stops = [s.evolve(n*len(s.layers)) for n in STOPS]
    return [float(abs(v[0])**2) for v in stops], float(
        np.sum(abs(stops[STOP-1][positions < CUT])**2)
    )


def return_curve(p, beta):
    # The integrand has Fourier degree at most n. No division at a closed gap.
    q = (1-p)*cos(beta) - p*np.cos(2*pi*np.arange(32)/32)
    b = (1-p)*sin(beta)
    t0, t1 = np.ones_like(q), q + 1j*b
    out = []
    for _ in STOPS:
        out.append(float(abs(np.mean(t1))**2))
        t0, t1 = t1, 2*q*t1-t0
    return out


def extended(p, beta, gamma, order):
    """Keep the one-contact price at both ends."""
    v = np.zeros(len(PATH), complex)
    v[START] = 1
    phase = np.exp(1j*beta*(-1)**np.arange(len(v)))
    phase[[0, -1]] *= np.exp(1j*gamma)
    c, t = sqrt(1-p), 1j*sqrt(p)
    observed = []
    for n in range(1, 21):
        for j in order:
            v[j], v[j+1] = c*v[j]+t*v[j+1], t*v[j]+c*v[j+1]
        v *= phase
        if n == STOP:
            assert v[0] == v[-1] == 0
            observed.append(float(np.sum(abs(v[:CUT])**2)))
        if n == 11:
            observed.append(float(abs(v[0])**2))
        if n in (13, 20):
            observed.append(float(abs(v[START])**2))
    return observed


def boundaries(line, end, order):
    """Infer both possible relative phases of the one-contact sites."""
    lo, hi = line["crossing"]
    t, u = line["folded_angle"]
    a, b = 1-hi, 1-lo
    y, z = bounds(end)
    cosines = [
        num/den for num, den in product(
            (a*a+lo*lo*a-z, b*b+hi*hi*b-y), (2*lo*a**1.5, 2*hi*b**1.5)
        )
    ]
    if min(cosines) <= -1 or max(cosines) >= 1:
        raise ValueError("Unresolved end phase")
    low, high = acos(max(cosines)), acos(min(cosines))
    da = asin(sqrt(hi))-asin(sqrt(lo))
    results = []
    for sign in (-1, 1):
        angle = sign*(low+high)/2 - (t+u)
        values = extended((lo+hi)/2, (t+u)/2, angle, order)[1:]
        error = len(order)*da + 3*(u-t) + high-low
        intervals = [
            [max(0.0, r-n*error-1e-10), min(1.0, r+n*error+1e-10)]
            for r, n in zip(values, (11, 13, 20), strict=True)
        ]
        results.append(dict(sign=sign, left_end_11=intervals[0], home_13_20=intervals[1:]))
    return results


def infer(first, second, order):
    """Both kinetic parameters come from unpulsed return counts alone."""
    a, b = bounds(first)
    lo, hi = 1-sqrt(b), 1-sqrt(a)
    products = [2*p*(1-p) for p in (lo, hi)]
    if lo <= 0.5 <= hi:
        products.append(0.5)
    u, v = min(products), max(products)
    y, z = bounds(second)
    cosines = [
        num/den for num, den in product(
            (a*a+u*u-z, b*b+v*v-y), (2*a*u, 2*b*v)
        )
    ]
    if min(cosines) <= -1 or max(cosines) >= 1:
        raise ValueError("Unresolved folded gap")
    beta = [acos(k)/2 for k in (max(cosines), min(cosines))]
    # q_max = p+(1-p)cos(beta). The nearer gap is independent of the sign alias.
    gap = [acos(p+(1-p)*cos(t)) for p, t in zip((hi, lo), beta, strict=True)]
    m = [sin(gap[0])/hi, sin(gap[1])/lo]
    speed = [p*t/sin(t) for p, t in zip((lo, hi), gap, strict=True)]
    centre = (lo+hi)/2, sum(beta)/2
    da = asin(sqrt(hi))-asin(sqrt(lo))
    db = beta[1]-beta[0]

    def interval(r, n, layers):
        e = n*(layers*da + db) + 1e-10
        return [max(0.0, r-e), min(1.0, r+e)]

    return dict(
        crossing=[lo, hi], folded_angle=beta, half_gap=gap, kinetic_inertia=m,
        required_square_speed=speed,
        predicted_returns=[interval(y, n, 2) for n, y in enumerate(return_curve(*centre)[2:], 3)],
        predicted_left=interval(extended(*centre, 0, order)[0], STOP, len(order)),
    )


def read(mounted=False):
    info, links = wiring(mounted)
    rng = np.random.default_rng(SEED)

    def counts(y):
        return sample(rng, (y, 1-y))

    rows = {}
    for f in (-1, 0):
        s, positions, outside = book(links, f)
        assert len(s.layers) == 6 and len(s.words) == len(PATH)
        order = [PATH.index(a) for a, _ in s.edges]
        home, left = flight(s, positions)
        raw = [counts(y) for y in home]
        changed = s.launch()
        for layer in s.layers:
            h = s._generator(layer)
            changed = expm(-0.5j*(h + np.diag(s.electric))) @ changed
        line = infer(*raw[:2], order)
        # Shift the sharp lower to the leftmost site, with its electric writes.
        at_end = np.asarray(positions == 0, dtype=complex)
        end = counts(float(abs(np.vdot(at_end, s.evolve(12, at_end)))**2))
        rows[str(f)] = dict(
            exterior=outside, order=order, home=raw, left=counts(left),
            first_two=line, end_return_2=end,
            options=boundaries(line, end, order),
            left_end_11=counts(float(abs(np.vdot(at_end, s.evolve(66)))**2)),
            home_13_20=[counts(float(abs(s.evolve(6*n)[0])**2)) for n in (13, 20)],
            half_rate_first=float(abs(changed[0])**2),
        )
    return dict(
        release=info["release"], seed=info["seed"], manifest_sha256=info["manifest_sha256"],
        archive_sha256=info["archive_sha256"], path=list(PATH), colours=[1, 2, 3],
        origin=PATH[START], left_of=PATH[CUT], travel_stop=STOP, local_counts_per_sweep=6,
        trials=TRIALS, sampling_seed=SEED, stops=list(STOPS), panels=rows,
        electron_rest_energy=None,
    )


if __name__ == "__main__":
    cli(read, __file__)
