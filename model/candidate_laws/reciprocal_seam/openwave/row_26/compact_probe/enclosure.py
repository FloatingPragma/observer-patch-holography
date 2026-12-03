"""The first local Ramsey reading of a second weak tag near a hidden compact source."""

import argparse
from collections import defaultdict
from fractions import Fraction
from functools import lru_cache
from hashlib import sha256
import json
from math import ceil, comb, factorial, log, sqrt
from pathlib import Path

import numpy as np

from ...receipts import matches


HERE = Path(__file__).resolve().parent
RADIUS = 6  # Half the maximum possible two-tag Laplacian energy range.
DEGREE = 64
EXPOSURES = (2, 4, 6)
SCALE = 10**12
SHOTS = 2**24


def require(condition, message):
    if not condition:
        raise ValueError(message)


def neighbors(size, edges):
    adj = [[] for _ in range(size)]
    for a, b in edges:
        require(0 <= a < size and 0 <= b < size and a != b and b not in adj[a],
                "Invalid material seam")
        adj[a].append(b)
        adj[b].append(a)
    return tuple(tuple(row) for row in adj)


def one_step(adj, word):
    """Twice the one-down-tag generator, on an integer column."""
    out = defaultdict(int)
    for site, value in word.items():
        out[site] += len(adj[site]) * value
        for nxt in adj[site]:
            out[nxt] -= value
    return {i: x for i, x in out.items() if x}


def two_step(adj, pairs, offset=0):
    """Twice the two-tag generator minus a scalar reference on unordered occupied ports."""
    out = defaultdict(int)
    for (a, b), value in pairs.items():
        diagonal = -offset
        for move, spectator in ((a, b), (b, a)):
            for nxt in adj[move]:
                if nxt != spectator:
                    diagonal += 1
                    key = (nxt, spectator) if nxt < spectator else (spectator, nxt)
                    out[key] -= value
        out[a, b] += diagonal * value
    return {i: x for i, x in out.items() if x}


def product(source, probe):
    """Two hard-core creation operators applied to the weak-upper preparation."""
    out = defaultdict(int)
    for a, va in source.items():
        for b, vb in probe.items():
            if a != b:
                out[min(a, b), max(a, b)] += va * vb
    return {i: x for i, x in out.items() if x}


def inner(left, right):
    return sum(value * right.get(key, 0) for key, value in left.items())


def first_contact(adj, edges, source, port):
    active = [(a, b) for a, b in edges if source.get(a, 0) != source.get(b, 0)]
    column = {port: 1}
    for power in range(len(adj)):
        hits = sum(column.get(a, 0) != column.get(b, 0) for a, b in active)
        if hits:
            return power, hits
        column = one_step(adj, column)
    return None  # Cayley-Hamilton makes every later contact term zero as well.


def moments(vector, step, degree):
    """Self-adjoint moments through degree using only half as many sparse steps."""
    norm = inner(vector, vector)
    out = []
    for _ in range(degree//2 + 1):
        out.append(Fraction(inner(vector, vector), norm))
        if len(out) > degree:
            break
        nxt = step(vector)
        out.append(Fraction(inner(vector, nxt), norm))
        vector = nxt
    return out[:degree+1]


def chebyshev_moments(raw):
    """Triangular inversion of x^k = 2^-k sum_j C(k,j) T_|k-2j|(x)."""
    out = [Fraction(1)]
    for k in range(1, len(raw)):
        interior = sum(comb(k, j)*out[abs(k-2*j)] for j in range(1, k))
        out.append((2**k*raw[k]-interior)/2)
    return out


@lru_cache(maxsize=len(EXPOSURES))
def coefficients(time, degree):
    """Exact cosine and negative-sine polynomials with a uniform complex-amplitude error."""
    # Expand the degree-160 Taylor polynomial in T_k. Drop degrees above the
    # requested limit *after* collecting their signed coefficients. Each T_k
    # is bounded by one on the full spectral interval.
    order = 160
    real = [Fraction(0)]*(order+1)
    imag = real.copy()
    x = time * RADIUS
    for m in range(order+1):
        phase = (1, -1, -1, 1)[m%4]
        weight = Fraction(phase * x**m, factorial(m)*2**m)
        quadrature = imag if m%2 else real
        for j in range(m+1):
            quadrature[abs(m-2*j)] += weight*comb(m, j)
    tail = Fraction(x**(order+1), factorial(order+1))
    return [(v[:degree+1], tail+sum(abs(a) for a in v[degree+1:])) for v in (real, imag)]


def probability_brackets(raw, time):
    # raw contains moments of 2H_2-12, and H_2 lies in [0,12].
    scaled = [moment / (2*RADIUS)**k for k, moment in enumerate(raw)]
    chebyshev = chebyshev_moments(scaled)
    intervals = []
    for weights, radius in coefficients(time, len(raw)-1):
        mean = (1 + sum(a*b for a, b in zip(weights, chebyshev, strict=True)))/2
        low, high = SCALE*(mean-radius/2), SCALE*(mean+radius/2)
        intervals.append([max(0, low.numerator//low.denominator),
                          min(SCALE, -(-high.numerator//high.denominator))])
    return intervals


def pointer_counts(address, interval):
    """Compare every simulated 32-bit pointer with both certified probability bounds."""
    law = np.random.PCG64(int.from_bytes(sha256(address.encode()).digest(), "big"))
    rng = np.random.Generator(law)
    lo, hi = [-(-v*2**32//SCALE) for v in interval]
    clicks = 0
    for _ in range(SHOTS//2**18):
        samples = rng.integers(2**32, size=2**18, dtype=np.uint32)
        count = np.count_nonzero(samples < lo)
        require(lo == hi or count == np.count_nonzero(samples < hi),
                "A pointer needs a narrower probability enclosure")
        clicks += int(count)
    return [clicks, SHOTS-clicks]


def port_reading(fixture):
    size = 12 * len(fixture.cells)
    edges = fixture.edges
    adj = neighbors(size, edges)
    port = fixture.cuts[0][1]
    source_cells = (0, fixture.outside)
    sources = [{12*cell + j: x for j, x in enumerate(fixture.columns[cell]) if x} for cell in source_cells]
    for source in sources:
        require(port not in source and inner(source, source) == 4 and
                one_step(adj, source) == {i: 6*x for i, x in source.items()}, "Different compact source")
    require(max(map(len, adj)) <= RADIUS, "Unexpected material degree")
    probe = {port: 1}
    contacts = [first_contact(adj, edges, source, port) for source in sources]
    blind_dimension = 0
    for cell, ring in enumerate(fixture.rings):
        if ring not in (1, 2):
            continue
        columns = [{12*cell+j: x for j, x in enumerate(ray) if x} for ray in fixture.basis[cell]]
        a, b = columns
        require(inner(a, a)*inner(b, b) > inner(a, b)**2, "Dependent shell orbitals")
        for orbital in columns:
            require(one_step(adj, orbital) == {i: 6*x for i, x in orbital.items()},
                    "Shell probe leaves its compact sector")
            for source in sources:
                joined = product(source, orbital)
                require(joined and not two_step(adj, joined, offset=12),
                        "A compact shell probe couples to the hidden stock")
        blind_dimension += len(columns)
    arms = [moments(product(source, probe), lambda v: two_step(adj, v, offset=12), DEGREE)
            for source in sources]
    differences = [a-b for a, b in zip(*arms, strict=True)]
    require(any(differences), "Inside and outside Ramsey moments still agree through the tested order")
    order = next(n for n, value in enumerate(differences) if value)
    coeff = Fraction(differences[order], 2**order * factorial(order))
    require(all(x is not None for x in contacts), "No resolved introduction of the contact term")
    # The physical Ramsey return uses H_2-3. Shift the computed 2H_2-12
    # moments back to the same phase convention as that return.
    local = [sum(comb(order, k)*6**(order-k)*arm[k] for k in range(order+1)) for arm in arms]
    blank = moments(probe, lambda v: one_step(adj, v), order)[order]
    def held_step(column):
        out = one_step(adj, column)
        for i, value in column.items():
            out[i] = out.get(i, 0) - 6*value
        return {i: x for i, x in out.items() if x}

    independent = moments(probe, held_step, DEGREE)
    brackets = {str(t): [probability_brackets(arm, t) for arm in [*arms, independent]] for t in EXPOSURES}
    native_inside, native_outside, held = brackets["6"]
    panels = {}
    for name, intervals in (("native", [native_inside, native_outside]), ("independent", [held, held])):
        panels[name] = [
            pointer_counts(f"local-ramsey-v1/{fixture.board}/{fixture.footprint}/{name}/{i}", xy[1])
            for i, xy in enumerate(intervals)
        ]
    return {
        "board": fixture.board, "footprint": fixture.footprint,
        "launch_station_port": [fixture.cells[port//12], port%12],
        "source_stations": [fixture.cells[i] for i in source_cells],
        "stationary_compact_shell_probe_dimension": blind_dimension,
        "first_contact_free_power_and_edge_count": contacts,
        "first_different_ramsey_moment_order": order,
        "twice_generator_moment_at_first_difference": [str(v) for v in [blank, *local]],
        "ramsey_coefficient_before_minus_i_to_order": str(coeff),
        "plus_reading_trillionths_xy_inside_outside_independent": brackets,
        "exposure_six_y_counts_inside_outside": panels,
    }


def result():
    from .source import fixtures

    inputs = fixtures()
    radius = sqrt(log(2 * 2 * len(inputs)/0.01)/SHOTS) + 2.0**-32
    return {"shots_per_arm": SHOTS, "inside_minus_outside_99_percent_radius_upper":
            ceil(radius*10**9)/10**9, "readings": [port_reading(f) for f in inputs]}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    measured = result()
    if args.verify:
        require(matches(HERE / "enclosure.json", measured), "Different compact-source Ramsey readings")
        print("Verified first contact and local Ramsey moments on six complete material graphs")
    else:
        print(json.dumps(measured, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
