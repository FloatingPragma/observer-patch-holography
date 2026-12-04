"""Pay for signed colour-stock bookings with local electric and magnetic readings."""

import argparse
from collections import Counter, defaultdict, deque
from fractions import Fraction
import json

import numpy as np
import sympy as sp

from ...electric import CHARGE_THIRDS, ElectricField, swap_term
from ..receipts import matches
from .source_chart import CAMERA_SHA256, HERE, load_chart, require


H = Fraction(1, 3)
NEUTRAL = 4


def rim(face):
    return tuple(zip(face, face[1:] + face[:1], strict=True))


def oriented(a, b):
    return ((a, b), 1) if a < b else ((b, a), -1)


def incidence(chart):
    """Keep the face controls that the donor's carrier can visit and return from."""
    faces = tuple(f for f in chart.faces if f[0] in chart.journal_distance)
    positions = {edge: i for i, edge in enumerate(chart.edges)}
    c = np.zeros((len(chart.edges), len(faces)), dtype=np.int64)
    for j, face in enumerate(faces):
        for a, b in rim(face):
            edge, sign = oriented(a, b)
            c[positions[edge], j] = sign
    return faces, c


def determinant_mod(matrix, prime):
    a = matrix.copy() % prime
    det = 1
    for j in range(len(a)):
        pivots = np.flatnonzero(a[j:, j])
        if not len(pivots):
            return 0
        i = j + int(pivots[0])
        if i != j:
            a[[i, j]] = a[[j, i]]
            det = -det
        pivot = int(a[j, j])
        det = det * pivot % prime
        factors = a[j+1:, j:j+1] * pow(pivot, -1, prime) % prime
        a[j+1:, j:] = (a[j+1:, j:] - factors * a[j, j:]) % prime
    return det


def control_certificate(chart):
    faces, c = incidence(chart)
    gram = c.T @ c
    upper = int(abs(gram).sum(axis=1).max())
    prime = 1009
    determinants = [determinant_mod(m, prime) for m in (gram, 9*np.eye(len(faces), dtype=np.int64)-gram)]
    require(all(determinants) and upper < 18, "The contraction theorem does not apply to this chart")
    reachable_edges = sum(a in chart.journal_distance for a, _ in chart.edges)
    return {"radius": chart.radius, "reachable_owners": len(chart.journal_distance),
            "reachable_seams": reachable_edges, "reachable_faces": len(faces),
            "unfilled_cycle_dimension": reachable_edges - len(chart.journal_distance) + 1 - len(faces),
            "gram_row_bound": upper, "prime": prime, "det_gram_and_9I_minus_gram_mod_p": determinants}


def shortest(chart, a, b):
    parent = {a: None}
    frontier = deque([a])
    while b not in parent:
        require(bool(frontier), "A commanded circuit cannot be reached")
        p = frontier.popleft()
        for q in sorted(chart.neighbors[p] - parent.keys()):
            parent[q] = p
            frontier.append(q)
    route = [b]
    while route[-1] != a:
        route.append(parent[route[-1]])
    return route[::-1]


class WorkReader:
    """One labelled mobile stock, identical neutral spectators, and a local booking work register."""

    def __init__(self, chart, label, initial):
        self.chart = chart
        self.field = ElectricField(chart.edges, initial, faces=chart.faces)
        self.stocks = dict.fromkeys(chart.owners, NEUTRAL)
        self.stocks[chart.donor] = label
        self.owner = chart.donor
        self.incident = defaultdict(list)
        for face in chart.faces:
            for a, b in rim(face):
                edge, sign = oriented(a, b)
                self.incident[edge].append((face, sign))
        self.work = Fraction(0)
        self.swaps = 0

    def budget(self):
        e2 = sum(self.field.read(*edge)**2 for edge in self.chart.edges)
        b2 = sum(b*b for b in self.field._magnetic.values())
        cross = sum(b * sum(self.field.read(a, z) for a, z in rim(f))
                    for f, b in self.field._magnetic.items())
        return (e2 + b2 - H*cross) * Fraction(1, 2)

    def book(self, a, b):
        require(b in self.chart.neighbors[a], "Booking crosses a refused contact")
        before = self.field.read(a, b)
        term = swap_term(self.stocks[a], self.stocks[b], before)
        self.field.apply_term(a, b, term)
        delta = self.field.read(a, b) - before
        edge, sign = oriented(a, b)
        magnetic = sign * sum(s*self.field._magnetic[f] for f, s in self.incident[edge])
        self.work += delta * (before + (delta - H*magnetic)/2)
        self.stocks[a], self.stocks[b] = term.left, term.right
        self.swaps += 1

    def move(self, path):
        require(path[0] == self.owner, "Lost mobile port")
        for a, b in zip(path, path[1:]):
            self.book(a, b)
        self.owner = path[-1]

    def circulate(self, face, count):
        if not count:
            return
        # A positive carrier moving clockwise adds negative oriented flux.
        walk = list(reversed(face)) if count > 0 else list(face)
        stem = shortest(self.chart, self.owner, walk[0])
        self.move(stem)
        for _ in range(abs(count)):
            self.move(walk + walk[:1])
        self.move(stem[::-1])


def opening(chart, length):
    """First oriented six-cycle continuing the enrolled donor-home booking."""
    paths = []
    for face in chart.faces:
        if chart.donor not in face:
            continue
        for order in (face, face[::-1]):
            i = order.index(chart.donor)
            around = order[i:] + order[:i]
            if around[1] == chart.home:
                paths.append(around)
    path = min(paths)[:length+1]
    require(len(path) == length+1 and chart.journal_distance[path[-1]] == length,
            "The booked path is not a shortest journal route")
    return path


def controller(chart, path, depth):
    """Round the exact radiation-cancelling drive on a small training chamber."""
    faces, raw = incidence(chart)
    c = sp.Matrix(raw.tolist())
    gram = c.T*c
    n = len(faces)
    eye, zero = sp.eye(n), sp.zeros(n)
    step = (eye-gram/9).row_join(eye/3).col_join((-gram/3).row_join(eye))
    launch = dict.fromkeys(zip(path, path[1:]), -1)
    j = sp.Matrix([launch.get((a,b), 0)-launch.get((b,a), 0) for a,b in chart.edges])
    x = gram.inv() * c.T * j
    residual = j - c*x
    stationary_cost = residual.dot(residual)/2
    # p(S)=(I-S+S²)^k; integer coefficients are pulses at consecutive forward ticks.
    clock = 2*depth+1
    z = sp.Symbol("z")
    coeff = sp.Poly((1-z+z*z)**depth, z)
    basis = (sp.eye(2*n)-step+step**2)**depth * eye.col_join(zero)
    target = -(step**clock) * x.col_join(sp.zeros(n, 1))
    real = basis.row_join(step*basis).inv() * target
    counts = [int(sp.floor(v + sp.Rational(1, 2))) for v in real]
    schedule = [Counter() for _ in range(clock+1)]
    for exponent in range(2*depth+1):
        weight = int(coeff.nth(exponent))
        for i, face in enumerate(faces):
            schedule[clock-exponent][face] += weight*counts[i]
            schedule[clock-exponent-1][face] += weight*counts[i+n]
    return schedule, Fraction(stationary_cost)


def replay(chart, path, schedule, label=1, initial=None):
    source = WorkReader(chart, label, initial)
    before = source.budget()
    initial_div = source.field.divergence()
    prior = source.field.read(path[1], path[0])
    source.move(path[:2])
    require(source.field.read(path[1], path[0])-prior == CHARGE_THIRDS[label], "Wrong opening charge transfer")
    source.move(path[1:])
    for tick, drives in enumerate(schedule):
        if tick:
            source.field.step(H)
        for face, count in sorted(drives.items()):
            require(face in chart.faces, "Drive not available on this aperture")
            source.circulate(face, count)
    div = source.field.divergence()
    charge = CHARGE_THIRDS[label]
    require(source.owner == path[-1] and all(source.stocks[p] == (label if p == path[-1] else NEUTRAL)
            and div.get(p, 0)-initial_div.get(p, 0) == charge*((p==path[-1])-(p==path[0]))
            for p in chart.owners), "Changed material endpoint or charge cut")
    final = source.budget()
    require(source.work == final - before, "Independent terminal field budget disagrees with local payments")
    return source.work, source.swaps


def report():
    charts = [load_chart(r) for r in (4, 8, 12, 24)]
    source = charts[0]
    trials = []
    for length in (1, 2, 3):
        path = opening(source, length)
        baseline, _ = replay(source, path, [])
        require(baseline == Fraction(length, 2), "Wrong integral-current floor")
        for depth in (1, 2, 3):
            schedule, lower = controller(source, path, depth)
            work, swaps = replay(source, path, schedule)
            require(lower <= work, "Returned more than the radiating part")
            trials.append({"route": list(path), "depth": depth, "waits": len(schedule)-1,
                           "full_swaps": swaps, "immediate_budget": str(baseline),
                           "reachable_infimum": str(lower), "terminal_budget": str(work),
                           "excess_over_infimum": str(work-lower)})
    path = opening(source, 2)
    fixed, _ = controller(source, path, 1)
    held = []
    for chart in charts:
        value, swaps = replay(chart, path, fixed)
        same_colour, _ = replay(chart, path, fixed, label=3)
        neutral, _ = replay(chart, path, fixed, label=NEUTRAL)
        whole, _ = replay(chart, path, fixed, label=5)
        archived, _ = replay(chart, path, fixed, initial=chart.primary)
        opposite, _ = replay(chart, path, fixed, label=5, initial=chart.primary)
        require(same_colour == value and neutral == 0 and whole == 9*value, "Failed charge controls")
        require((3*archived+opposite)/12 == value, "The common background changes the even field response")
        held.append({"radius": chart.radius, "full_swaps": swaps, "charged": str(value),
                     "neutral": str(neutral), "negative_whole": str(whole),
                     "archived_background_budget_change": str(archived),
                     "archived_background_negative_whole": str(opposite)})
    return {"camera_sha256": CAMERA_SHA256, "faces": [list(f) for f in incidence(source)[0]],
            "controllability": [control_certificate(c) for c in charts], "driven_trials": trials,
            "same_drive_on_other_apertures": held}


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--verify", action="store_true")
    args = cli.parse_args()
    result = report()
    if args.verify:
        require(matches(HERE / "field-control.json", result), "Different attainable work")
        print("Verified local work, fixed-endpoint drives and four finite controllability certificates.")
    else:
        print(json.dumps(result, indent=2))
