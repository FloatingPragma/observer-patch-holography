"""Two stationary sources that match every single-holder observable on the 52–40 booking."""
import argparse
from hashlib import sha256
from itertools import combinations
import json
import math
from pathlib import Path

import numpy as np
import sympy as sp

from . import release

HERE = Path(__file__).resolve().parent
EXPECTED_SOURCE = "c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac"
LOCAL = (0, 2, 4, 5, 6, 7)
JOINT = (1, 2, 5, 6, 7, 8, 9, 10, 12, 13)


def stationary_diagonals(hamiltonian, selectors):
    # Projection onto the simple-spectrum Hamiltonian's polynomial algebra
    # in the Hilbert–Schmidt inner product gives exact discarded-phase means.
    m = 18 * hamiltonian
    n = m.rows
    poly = m.charpoly().as_poly()
    assert poly.gcd(poly.diff()).degree() == 0
    roots = [interval for interval, multiplicity in poly.intervals(eps=sp.Rational(1, 10**13))
             if multiplicity == 1]
    assert len(roots) == n
    gaps = [(high[0]-low[1], high[1]-low[0]) for low, high in combinations(roots, 2)]
    min_gap = min(a/18 for a, b in gaps)
    assert min_gap > 0
    residual = max(math.pi * float((b-a)/(b+a))/2 for a, b in gaps)
    assert residual < 1e-8
    powers, traces = [], []
    power = sp.eye(n)
    for k in range(2*n-1):
        d = power.diagonal()
        if k < n:
            powers.append(d)
        traces.append(sum(d))
        if k+1 < 2*n-1:
            power = power*m
    v = sp.Matrix.vstack(*powers)
    gram = sp.Matrix(n, n, lambda i, j: traces[i+j])
    diag = v.T * gram.inv(method="DM") * (v*selectors)
    return diag, min_gap, residual


def minor_counts(matrix, prime):
    assert sp.isprime(prime)
    reduced = [[int(x.p)*pow(int(x.q), -1, prime) % prime for x in matrix.row(i)]
               for i in range(matrix.rows)]
    minors = {(): 1}
    for r in range(matrix.rows):
        minors = {c: sum((-1)**(r+j) * reduced[r][k] * minors[c[:j]+c[j+1:]]
                         for j, k in enumerate(c)) % prime
                  for c in combinations(range(matrix.cols), r+1)}
    return sum(x != 0 for x in minors.values())


def contrast(readers, indices, energies):
    null = readers[:, indices].nullspace()
    assert len(null) == 1
    v = null[0]
    v /= sum(x for x in v if x > 0)
    energy = (energies[:, indices]*v)[0]
    if energy < 0:
        v, energy = -v, -energy
    assert energy > 0 and readers[:, indices]*v == sp.zeros(readers.rows, 1)
    assert sum(x for x in v if x > 0) == 1 and sum(x for x in v if x < 0) == -1
    signed = sp.zeros(energies.cols, 1)
    for i, x in zip(indices, v):
        assert x != 0
        signed[i] = x
    return signed, energy


def booked_counts(words, terms, swaps, densities, target, error_density, seed):
    copies = 2**22
    rng = np.random.default_rng(seed)
    readings, estimates, ranges = [], [], []
    for rho in densities:
        bank, estimate, bounds = [], 0., []
        for k in range(len(terms)):
            parity = (np.eye(len(words))-np.asarray(swaps[k], dtype=float))/2
            odd = float(np.trace(parity @ rho))
            count = int(rng.binomial(copies, round(odd, 12)))
            flux2 = np.array([w[1][k]**2 for w in words])
            maximum = max(flux2)/18
            weights = [float(sum(np.diag(rho)[flux2 == f])) for f in sorted(set(flux2))]
            bins = rng.multinomial(copies, np.maximum(np.round(weights, 12), 0)/sum(np.maximum(np.round(weights, 12), 0)))
            energy = sum(int(n)*int(f) for n, f in zip(bins, sorted(set(flux2))))/(18*copies)
            estimate += count/copies + energy
            bank.append(dict(odd=count, flux_squared={str(int(f)):int(n)
                            for f, n in zip(sorted(set(flux2)), bins)}))
            bounds += [1, float(maximum)]
        estimates.append(estimate)
        ranges += bounds
        readings.append(bank)
    estimate = estimates[0]-estimates[1]
    err = math.sqrt(math.log(200)*sum(x*x for x in ranges)/(2*copies))
    err += (error_density + 1e-10)*sum(ranges)
    assert abs(estimate-float(target)) < err
    return dict(copies_per_bank=copies, arms=readings, contrast=round(estimate, 8),
                interval_99=[round(estimate-err-1e-8, 8), round(estimate+err+1e-8, 8)])


def run(archive=None):
    nodes, edges, cut = release.archive(archive)
    pin = json.loads((HERE/"source.json").read_bytes())
    assert pin["manifest_sha256"] == EXPECTED_SOURCE
    words, terms, swaps, _ = release.chamber(edges)
    h = sum(terms, sp.zeros(len(words)))
    classes = {}
    for i, (stocks, flux) in enumerate(words):
        key = stocks[:2], tuple(sorted(stocks[2:4])), tuple(sorted(stocks[4:6]))
        classes.setdefault(key, []).append(i)
    groups = list(classes.values())
    initial = sp.Matrix(len(words), len(groups), lambda i, j: sp.Rational(int(i in groups[j]), len(groups[j])))
    assert len(groups) == 14
    diag, gap, residual = stationary_diagonals(h, initial)
    # At each leaf its stock fixes its incident inner flux. A change of stock
    # leaves a distinct stock record on the traced-out remainder of the chamber.
    for k in range(2, 6):
        for stock in (1, 4, 5):
            assert len({flux[k-1] for stocks, flux in words if stocks[k] == stock}) == 1
        assert all(a[0][:k]+a[0][k+1:] != b[0][:k]+b[0][k+1:]
                   for a, b in combinations(words, 2) if a[0][k] != b[0][k])
    def read_leaf(k, stock):
        return sp.Matrix([[int(w[0][k] == stock) for w in words]])*diag
    for stock in (1, 4, 5):
        assert read_leaf(2, stock) == read_leaf(3, stock) and read_leaf(4, stock) == read_leaf(5, stock)
    local = sp.Matrix.vstack(sp.ones(1, len(groups)), *(read_leaf(k, stock)
                             for k in (2, 4) for stock in (4, 5)))
    sharp = sorted({w[0][2:] for w in words})
    joint = sp.Matrix([[int(w[0][2:] == key) for w in words] for key in sharp])*diag
    energies = h.diagonal()*initial
    cuts = {str(p): minor_counts(local, p) for p in (1000003, 1000033)}
    assert set(cuts.values()) == {math.comb(14, 5)}
    eigen, vectors = np.linalg.eigh(np.asarray(h, dtype=float))
    assert min(np.diff(eigen)) >= float(gap)-1e-12
    independent = vectors**2 @ ((vectors**2).T @ np.asarray(initial, dtype=float))
    assert np.max(abs(independent-np.asarray(diag, dtype=float))) < 1e-11
    results = {}
    for label, reader, indices in (("single_holder", local, LOCAL), ("joint_sharp", joint, JOINT)):
        v, energy = contrast(reader, indices, energies)
        positive = v.applyfunc(lambda x: max(0, x))
        negative = v.applyfunc(lambda x: max(0, -x))
        densities = []
        for first in (positive, negative):
            prob = np.asarray(initial*first, dtype=float).ravel()
            rho = (vectors @ np.diag((vectors**2).T@prob)) @ vectors.T
            assert abs(rho.trace()-1) < 1e-12
            densities.append(rho)
        delta = densities[0]-densities[1]
        assert abs(np.trace(delta@np.asarray(h, dtype=float))-float(energy)) < 1e-12
        assert local*v == sp.zeros(local.rows, 1)
        probabilities = local*positive
        assert probabilities == local*negative
        # Previously registered controls use the two original dephased sharp openings.
        original = local[:, 0]-local[:, 1]
        assert max(abs(x) for x in original) > sp.Rational(1, 10)
        results[label] = dict(orbit_count=len(indices), arm_selectors={str(j):str(v[j]) for j in indices},
                             contrast_contact_units=round(float(energy), 12),
                             single_holder_stock_probabilities=[round(float(x), 12) for x in probabilities[1:]],
                             original_opening_maximum_stock_contrast=round(float(max(abs(x) for x in original)), 12),
                             energy_counts=booked_counts(words, terms, swaps, densities, energy,
                                                         math.sqrt(30)*residual, 20261209261 if label == "single_holder" else 20261209262))
    return dict(release=pin["release"], run=pin["run"], manifest_sha256=EXPECTED_SOURCE,
                input_sha256=sha256((HERE/"source.json").read_bytes()).hexdigest(),
                owners=nodes, representative_stocks_per_orbit=[list(words[g[0]][0]) for g in groups],
                outer_contacts=[[u, v] for u, v, *_ in cut], energy_levels=h.rows,
                worst_individual_wait_upper=round(math.pi/float(gap)+1e-6, 6),
                rounded_wait_coherence_bound=1e-8,
                distinct_gap_pairs=math.comb(h.rows, 2), nonzero_five_column_minors=cuts,
                protocols=results)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--run", type=Path, help="verify the twelve source rows against the mounted archive")
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    report = run(args.run)
    if args.verify:
        if json.loads((HERE/"matched-rim.json").read_text()) != report:
            raise SystemExit("Stationary source report differs")
        print("Verified both stationary source preparations, both modular rank certificates and the two energy banks.")
    else:
        print(json.dumps(report, indent=2))
