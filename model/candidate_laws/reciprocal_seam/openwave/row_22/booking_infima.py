"""Least field-contrast budget for all measured one-third bookings on the radius-24 chart."""

import argparse
from collections import defaultdict, deque
from dataclasses import replace
from fractions import Fraction
from itertools import product
import json
from math import isqrt

import numpy as np
import sympy as sp

from ..receipts import matches
from .field_control import control_certificate, incidence, oriented, rim
from .native_work import drive
from .relaxed_potential import exact_minimum
from .source_chart import CAMERA_SHA256, HERE, MANIFEST_SHA256, booking_bank, load_chart, require


def tree(neighbors, root):
    parents = {root: None}
    frontier = deque([root])
    while frontier:
        p = frontier.popleft()
        for q in sorted(neighbors[p] - parents.keys()):
            parents[q] = p
            frontier.append(q)
    return parents


def boundary_walks(chart, neighbors, edges):
    """Keep the original cyclic slot order after removing seams without a selected face."""
    rotation = {p: sorted(peers, key=lambda q: chart.slots[p, q]) for p, peers in neighbors.items()}
    darts = {(a, b) for edge in edges for a, b in (edge, edge[::-1])}
    walks = []
    while darts:
        start = min(darts)
        a, b = start
        walk = []
        while True:
            darts.remove((a, b))
            walk.append(a)
            around = rotation[b]
            a, b = b, around[(around.index(a) + 1) % len(around)]
            if (a, b) == start:
                break
        walks.append(tuple(walk))
    return walks


def cycle_word(edges, walk):
    word = np.zeros(len(edges), dtype=np.int64)
    for a, b in rim(walk):
        key, sign = oriented(a, b)
        word[edges[key]] += sign
    return word


def integer_minimum(a, b, k):
    """Minimize a + b·n + nᵀKn/2 within the known one-link ceiling, n integral."""
    if not len(b):
        return min(a, sp.Rational(1, 2)), [] if a <= sp.Rational(1, 2) else None, a, 1
    inverse = k.inv()
    centre = -inverse*b
    relaxed = a - (b.T*inverse*b)[0]/2
    ceiling = min(sp.Rational(1, 2), a)
    bounds = []
    for i, x in enumerate(centre):
        # (n_i-x_i)^2 <= 2(ceiling-relaxed)(K^-1)_ii for every competing sector.
        square = 2*(ceiling-relaxed)*inverse[i, i]
        if square < 0:
            return ceiling, None, relaxed, 0
        radius = isqrt(int(sp.ceiling(square))) + 1
        bounds.append(range(int(sp.ceiling(x))-radius, int(sp.floor(x))+radius+1))
    best, winner = ceiling, None
    visits = 0
    for indices in product(*bounds):
        n = sp.Matrix(indices)
        value = a + b.dot(n) + (n.T*k*n)[0]/2
        visits += 1
        if value < best or value == best and winner is None:
            best, winner = value, list(indices)
    return best, winner, relaxed, visits


class FaceSector:
    def __init__(self, chart, sites, neighbors):
        self.neighbors = {p: neighbors[p] for p in sites}
        self.edges = {e: i for i, e in enumerate(sorted((p, q) for p in sites for q in neighbors[p] if p < q))}
        faces = [f for f in chart.faces if f[0] in sites]
        c = np.column_stack([cycle_word(self.edges, f) for f in faces])
        walks = boundary_walks(chart, self.neighbors, self.edges)
        require(len(walks) == len(self.edges) - len(sites) + 2, "Unexpected rotation-system genus")
        # Cancel one orientation of each available face. A one-face component
        # has the same circuit on its inside and outside, with opposite signs.
        words = [cycle_word(self.edges, w) for w in walks]
        for face in c.T:
            i = next(i for i, w in enumerate(words) if np.array_equal(w, face) or np.array_equal(w, -face))
            del words[i], walks[i]
        exterior = max(range(len(walks)), key=lambda i: (len(walks[i]), walks[i]))
        del words[exterior], walks[exterior]
        self.holes = tuple(walks)
        self.l = np.column_stack(words) if words else np.zeros((len(self.edges), 0), dtype=np.int64)
        # Chord coordinates identify integral cycles with Z^(E-V+1).
        # A determinant of ±1 proves these particular walks generate the full lattice.
        parents = tree(self.neighbors, min(sites))
        tree_edges = {tuple(sorted((p, q))) for p, q in parents.items() if q is not None}
        chords = [i for e, i in self.edges.items() if e not in tree_edges]
        chord_basis = np.column_stack((c, self.l))[chords, :]
        det = int(sp.SparseMatrix(chord_basis.tolist()).to_DM().det())
        require(abs(det) == 1, "The selected circuits omit integral period sectors")
        self.c = c
        gram = sp.SparseMatrix((c.T@c).tolist()).to_DM()
        numerator, denominator = gram.inv_den(method="rref")
        self.inverse_num = np.array(numerator.to_Matrix().tolist(), dtype=object)
        self.inverse_den = int(denominator)
        self.summary = {"least_owner": min(sites), "owners": len(sites), "edges": len(self.edges),
                        "faces": len(faces), "hole_rims": [list(w) for w in walks], "chord_determinant": det}

    def minimum(self, donor, home):
        j = np.zeros(len(self.edges), dtype=np.int64)
        parents = tree(self.neighbors, donor)
        b = home
        while b != donor:
            a = parents[b]
            edge, sign = oriented(a, b)
            j[self.edges[edge]] -= sign  # Outward reading for positive charge leaving a.
            b = a
        controls = np.column_stack((j, self.l))
        curls = self.c.T @ controls
        # Gram of the words after orthogonal projection off all selected face circulations.
        numerator = (controls.T @ controls).astype(object)*self.inverse_den - curls.T@self.inverse_num@curls
        metric = sp.Matrix(numerator.tolist())/self.inverse_den
        k = metric[1:, 1:]
        require(not len(self.holes) or bool(k.is_positive_definite), "Singular remaining periods")
        return integer_minimum(metric[0, 0]/2, metric[1:, 0], k)


PULSES = ((1, -2, 3, -2, 1), (1, -3, 6, -7, 6, -3, 1))


def finite_witnesses(chart, sources):
    """Commission a single-face pulse against each opening, then replay every selected swap."""
    faces, c = incidence(chart)
    gram = c.T @ c
    edges = {edge: i for i, edge in enumerate(chart.edges)}
    curls = []
    for row in sources:
        edge, sign = oriented(row["home"], row["donor"])
        curls.append(sign*c[edges[edge]])

    # For B, the polarization of twice the budget, B(S^t(x,0),(y,0))
    # equals y^T T_t(I-CC^T/18)x. T_t is the cosine Chebyshev polynomial.
    # Propagate its face readings on all openings and on each unit face drive.
    # Entries at tick t have denominator 2*9^t. The finite clock and the
    # bounds |B(face,face)|<=6, |B(opening,face)|<=sqrt(6) keep int64 exact.
    clock = 14
    scale = 2*9**clock
    x = np.column_stack((*curls, gram))
    m = 18*np.eye(len(faces), dtype=np.int64) - gram
    moments = [2*x, m @ x]
    for _ in range(2, clock+1):
        moments.append(m @ moments[-1] - 81*moments[-2])
    crosses, diagonals = [], []
    for tick, moment in enumerate(moments):
        aligned = moment * 9**(clock-tick)
        crosses.append(aligned[:, :len(sources)])
        diagonals.append(aligned[:, len(sources):].diagonal())

    # Rank by last tick, then degree, then deterministic face order. Both
    # polarities are allowed, and a passing pulse must strictly beat the sham.
    winners = {}
    for last in range(clock+1):
        for coeff in PULSES:
            lag = last + 1 - len(coeff)
            if lag < 0:
                continue
            norm = sum(a*b*diagonals[abs(i-j)] for i, a in enumerate(coeff)
                       for j, b in enumerate(coeff))
            cross = sum(a*crosses[lag+i] for i, a in enumerate(coeff))
            savings = 2*abs(cross) - norm[:, None]
            for col in range(len(sources)):
                if col in winners:
                    continue
                passing = np.flatnonzero(savings[:, col] > 0)
                if len(passing):
                    f = int(passing[0])
                    sign = -int(np.sign(cross[f, col]))
                    contrast = Fraction(scale-int(savings[f, col]), 2*scale)
                    winners[col] = lag, tuple(sign*a for a in coeff), faces[f], contrast
    results = []
    for i, source in enumerate(sources):
        camera = replace(chart, donor=source["donor"], home=source["home"])
        if i in winners:
            lag, word, face, expected = winners[i]
            schedule = [{} for _ in range(lag)] + [{face:a} for a in word]
            settings = {"first_pulse_tick": lag, "face": list(face), "circulations": list(word)}
        else:
            schedule, settings, expected = [], None, Fraction(1, 2)
        measured = drive(camera, schedule)
        require(Fraction(measured["field_contrast_budget"]) == expected,
                "The full native stock replay disagrees with the spectral pulse calculation")
        results.append({"pulse": settings, "waits": max(len(schedule)-1, 0), **measured})
    return results


def report():
    chart = load_chart(24)
    certify = control_certificate(chart)
    neighbors = defaultdict(set)
    for face in chart.faces:
        for a, b in rim(face):
            neighbors[a].add(b)
            neighbors[b].add(a)
    components, owner = [], {}
    for p in sorted(neighbors):
        if p in owner:
            continue
        sites = set(tree(neighbors, p))
        component = FaceSector(chart, sites, neighbors)
        components.append(component.summary)
        owner.update(dict.fromkeys(sites, component))
    cases = []
    sources = booking_bank(chart)["neutral_colour_bookings"]
    finite = finite_witnesses(chart, sources)
    for source, witness in zip(sources, finite, strict=True):
        a, b = source["donor"], source["home"]
        require(a in chart.journal_distance and b in chart.journal_distance, "Outside the control certificate")
        sector = owner.get(a)
        if sector is not None and sector is owner.get(b):
            minimum, winding, relaxed, visits = sector.minimum(a, b)
            row = {"component": sector.summary["least_owner"], "integer_windings": winding,
                   "sector_box_size": visits, "face_backed_gauss_minimum": str(relaxed)}
        else:
            # At any budget below 1/2 every seam without a face has zero integral
            # contrast. The remaining graph cannot supply these opposite divergences.
            minimum, row = sp.Rational(1, 2), {"component": None}
        gauss = sp.Rational(exact_minimum(chart.edges, a, b))/2
        require(gauss <= minimum <= sp.Rational(1, 2), "Violates the open Gauss or immediate-booking bound")
        # All sharp contrast words on a finite schedule are in Z[1/3]. Twice
        # the budget must also be in Z[1/3], including the E-B cross term.
        divisor = int(sp.denom(2*minimum))
        while divisor % 3 == 0:
            divisor //= 3
        attained = minimum == sp.Rational(1, 2)
        require(attained or divisor != 1, "The lower budget needs a separate finite-attainment decision")
        paid = sp.Rational(witness["field_contrast_budget"])
        require((attained and paid == minimum) or (minimum < paid < sp.Rational(1, 2)),
                "The finite native experiment missed an improvable booking")
        cases.append({"donor": a, "home": b, "in_row12_cohort": source["in_row12_cohort"],
                      "infimum": str(minimum), "attained_on_opening": attained,
                      "twice_budget_denominator_without_threes": str(divisor),
                      "strictly_above_full_gauss": bool(minimum > gauss), "finite_witness": witness, **row})
    return {"camera_sha256": CAMERA_SHA256, "manifest_sha256": MANIFEST_SHA256,
            "control_certificate": certify, "face_backed_components": components,
            "finite_pulse_protocol": {"coefficients": [list(w) for w in PULSES],
                                      "latest_tick": 14, "wait_only_contrast": "1/2"},
            "bookings": cases}


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--verify", action="store_true")
    args = cli.parse_args()
    result = report()
    if args.verify:
        require(matches(HERE / "booking-infima.json", result), "Different integer-sector infima")
        print(f"Verified the absolute controlled field-contrast infimum for {len(result['bookings'])} bookings.")
    else:
        print(json.dumps(result, indent=2))
