"""Exact native source and calorimeter checks for the OW-09 and OW-22 research tasks.

A resolved local SWAP sign gives (I+sS)/2. For two local eigenrays of
the same seam turn the post-sign turn gives both permutations the same
phase; it cancels in the clock counts. Each sector instrument measures the
pair of output levels. This reduction also applies to diagonal marginals
of a remote pinned pair. Full-register checks are in the source packet.
"""
from collections import Counter, deque
from fractions import Fraction
from itertools import product
import json


def signs(left, right):
    outputs = Counter()
    for sign in (1, -1):
        amplitudes = Counter()
        amplitudes[left, right] += Fraction(1, 2)
        amplitudes[right, left] += Fraction(sign, 2)
        for key, value in amplitudes.items():
            outputs[sign, *key] = value**2
    assert sum(outputs.values()) == 1
    return outputs


def donor_series(fresh):
    starts = {(1, 0): Fraction(1)}
    series = []
    for _ in range(12):
        updated = Counter()
        for (donor, old), weight in starts.items():
            for (_, d, arrived), p in signs(donor, 0 if fresh else old).items():
                updated[d, arrived] += weight*p
        starts = updated
        series.append(sum(p for (d, _), p in starts.items() if d == 1))
    return series


def stored(donor):
    return sum(v*weight for (_, _, v), weight in signs(donor, 0).items())


def pair_heat():
    single = sum(stored(level) for level in range(3))/3
    # Two terminal sources have the same one-pin marginal and different joint level records.
    pairs = [[(n, (n+shift)%3) for n in range(3)] for shift in (0, 1)]
    return [sum(stored(a)+stored(b) for a,b in source)/3 - 2*single for source in pairs]


def paid_link_control():
    edges = ((0,1), (1,2), (2,3), (0,4), (4,5), (5,3), (1,4))
    minima = {}
    for flux in product(range(3), repeat=len(edges)):
        net = [0]*6
        for (a,b), f in zip(edges, flux):
            net[a] += f
            net[b] -= f
        q = [v%3 for v in net]
        if q.count(1) == q.count(2) == 1:
            pair = (q.index(1), q.index(2))
            cost = sum(v != 0 for v in flux)
            minima[pair] = min(minima.get(pair, len(edges)), cost)
    for origin in range(6):
        dist, queue = {origin:0}, deque([origin])
        while queue:
            at = queue.popleft()
            for a,b in edges:
                if at not in (a,b):
                    continue
                dest = a+b-at
                if dest not in dist:
                    dist[dest] = dist[at]+1
                    queue.append(dest)
        for dest,distance in dist.items():
            if dest != origin:
                assert minima[origin,dest] == distance
    return len(minima)


if __name__ == "__main__":
    survival, reuse, heat = donor_series(True), donor_series(False), pair_heat()
    assert survival == [Fraction(1, 2**n) for n in range(1,13)]
    assert set(reuse) == {Fraction(1,2)} and heat == [0,0]
    print(json.dumps({"fresh_12":str(survival[-1]), "reused_12":str(reuse[-1]),
                      "two_pin_store_excess":[str(n) for n in heat],
                      "paid_link_pairs_with_minimum_equal_to_distance":paid_link_control()}))
