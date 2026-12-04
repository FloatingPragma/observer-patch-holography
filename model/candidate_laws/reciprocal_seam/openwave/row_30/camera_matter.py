"""Transfer the regular neutral-stock prediction to two open Level 202 camera graphs."""

import argparse
from collections import Counter, defaultdict
from fractions import Fraction
import json
from math import exp, factorial, pi
from pathlib import Path

import networkx as nx
import numpy as np
from scipy.sparse import diags
from scipy.sparse.linalg import expm_multiply

from model.experiments.joined_seam.replay import KAPPA, LOADS, VACANT, WEAK_UP
from ...electric import CHARGE_THIRDS, swap_term
from ..receipts import matches
from ..row_02.defect_comparison.particle_catalogue.screen_geometry import screen_coordinates
from ..row_04.phase_domain import APERTURE_SHA256, require
from ..row_29.spatial_carrier import camera_charts


OUT = Path(__file__).with_name("camera-matter.json")
PRIME = 65521
PULSES = ((0, 0), (32, 16), (31, 14), (33, 14))
WAITS = (0.5, 2, 4)
SHOTS = 2**24
SEED = 300492
GRID = 2**40


def graph_sector(sites, edges):
    """Keep the received contrast and exchange on each bond of the enrolled preparation."""
    write = swap_term(WEAK_UP, VACANT, Fraction(2, 3))
    require((write.left, write.right, write.flux, write.amplitude) == (VACANT, WEAK_UP, write.prior_flux, 1)
            and CHARGE_THIRDS[WEAK_UP] == CHARGE_THIRDS[VACANT] == 0, "The material hop changes the field")
    contrast = KAPPA * (LOADS[WEAK_UP] - LOADS[VACANT])**2
    require(contrast == 8, "Unexpected neutral-stock bond energy")
    graph = nx.Graph()
    graph.add_nodes_from(sites)
    graph.add_edges_from(edges)
    adjacency = nx.to_scipy_sparse_array(graph, nodelist=sites, dtype=int, format="csr")
    degree = np.asarray(adjacency.sum(axis=1)).ravel()
    twice_h = diags((2 * contrast + 1) * degree, dtype=int, format="csr") - adjacency
    return graph, degree, twice_h


def modular_rank(rows):
    """An invertible minor over a prime field gives the same lower bound over Q."""
    pivots = {}
    for row in rows:
        col = {i: int(v) % PRIME for i, v in row.items() if v % PRIME}
        while col:
            i = min(col)
            coeff = col[i]
            if i not in pivots:
                inverse = pow(coeff, -1, PRIME)
                pivots[i] = {j: v * inverse % PRIME for j, v in col.items()}
                break
            for j, v in pivots[i].items():
                value = (col.get(j, 0) - coeff * v) % PRIME
                if value:
                    col[j] = value
                else:
                    col.pop(j, None)
    return len(pivots)


def dark_spectrum(graph, sites, side_a, degree, carrier):
    rank = modular_rank(dict(zip(carrier.indices[i:j], carrier.data[i:j], strict=True))
                        for i, j in zip(carrier.indptr[:-1], carrier.indptr[1:], strict=True))
    require(rank == len(sites), "The regular carrier line survives on the finite graph")
    classes = []
    twins = []
    index = {p: i for i, p in enumerate(sites)}
    for sub in (True, False):
        for d in range(4):
            support = [p for i, p in enumerate(sites) if side_a[i] == sub and degree[i] == d]
            identical = defaultdict(list)
            for p in support:
                identical[tuple(sorted(graph[p]))].append(p)
            incidence_rank = modular_rank({index[q]: 1 for q in graph[p]} for p in support)
            nullity = len(support) - incidence_rank
            # Isolated owners and differences of identical columns are explicit kernel vectors.
            witnessed = sum(len(ps) - int(bool(peers)) for peers, ps in identical.items())
            require(witnessed == nullity, "Unresolved single-sublattice material line")
            for peers, ps in identical.items():
                if peers and len(ps) > 1:
                    twins.append((peers, ps))
            classes.append(["A" if sub else "B", d, len(support), int(nullity)])
    return {"rank_of_twice_H_minus_51I": rank, "pure_sublattice_columns": ["side", "degree", "sites", "nullity"],
            "pure_sublattice_lines": classes}, twins


def dirac_arrivals(graph, sites, side_a, uv):
    """First exact load amplitude on B under a k=(32,16)/48 launch on A."""
    # Work in Z[z]/(z²+z+1) for the phase z = exp(2 pi i/3).
    root = ((1, 0), (0, 1), (-1, -1))
    words = [root[(2*int(m)+int(n)) % 3] if a else (0, 0) for a, (m, n) in zip(side_a, uv, strict=True)]
    index = {p: i for i, p in enumerate(sites)}
    peers = [[index[q] for q in graph[p]] for p in sites]
    unseen = {i for i in range(len(sites)) if not side_a[i]}
    first = {}
    for k in range(1, len(sites) + 1):
        updated = []
        for i, nbrs in enumerate(peers):
            diag = 17 * (len(nbrs) - 3)
            a, b = words[i]
            updated.append((diag*a - sum(words[j][0] for j in nbrs), diag*b - sum(words[j][1] for j in nbrs)))
        words = updated
        arrivals = {i for i in unseen if words[i] != (0, 0)}
        first.update(dict.fromkeys(arrivals, k))
        unseen -= arrivals
        if all(not peers[i] for i in unseen):
            break
    return {str(k): n for k, n in sorted(Counter(first.values()).items())}, len(unseen), first


def amplitude_bound(t, distance):
    """Bound the complex amplitude error multiplied by sqrt(number of A sites)."""
    x = 1.5 * abs(t)
    if x < distance + 1:
        return 2 * x**distance / factorial(distance) / (1-x/(distance+1))
    return 2 * exp(x)


def counter(rng, outcomes):
    cumulative = np.rint(GRID * np.cumsum([0., *outcomes])).astype(np.int64)
    require(cumulative[-1] == GRID and min(np.diff(cumulative)) >= 0, "Invalid detector distribution")
    return list(map(int, rng.multinomial(SHOTS, np.diff(cumulative) / GRID)))


def acquire(camera, edges, rng):
    sites = sorted(p for p, _ in camera["sites"])
    ring = dict(camera["sites"])
    coords = screen_coordinates("l202", sites)
    side_a = coords[:, 0] % 3 == 1
    base = coords[np.flatnonzero(side_a)[0]]
    uv = (coords[:, 1:] - base[1:]) // 3
    require(np.all((coords[side_a, 1:] - base[1:]) % 3 == 0), "Nonintegral A translation")
    index = {p: i for i, p in enumerate(sites)}
    graph, degree, twice_h = graph_sector(sites, edges)
    # A to B displacements consist of one -2 and two +1 barycentric units.
    headings = {(-2, 1, 1), (1, -2, 1), (1, 1, -2)}
    for p, q in edges:
        i, j = index[p], index[q]
        if not side_a[i]:
            i, j = j, i
        require(side_a[i] and not side_a[j] and tuple(coords[j] - coords[i]) in headings, "Different bond chart")
    defects = [p for p, d in zip(sites, degree, strict=True) if d < 3]
    distances = nx.multi_source_dijkstra_path_length(graph, defects)
    b_sites = [p for i, p in enumerate(sites) if not side_a[i]]
    interior = min(b_sites, key=lambda p: (-distances[p], p))
    edge = min((p for p in b_sites if 0 < graph.degree(p) < 3), key=lambda p: (ring[p], p))
    centered = twice_h - diags(np.full(len(sites), 51), dtype=int, format="csr")
    spectrum, twins = dark_spectrum(graph, sites, side_a, degree, centered)
    orders, dark, first = dirac_arrivals(graph, sites, side_a, uv)
    twin_read = []
    for peers, pair in twins:
        require(len(peers) == 1 and len(pair) == 2, "Unregistered compact control")
        for sign in (-1, 1):
            psi = np.zeros(len(sites))
            psi[index[pair[0]]], psi[index[pair[1]]] = 1/np.sqrt(2), sign/np.sqrt(2)
            evolution = expm_multiply(-1j*centered/16, psi)  # exposure 1/8
            prob = abs(evolution[index[peers[0]]])**2
            twin_read.append({"leaves": pair, "receiver": peers[0], "relative_sign": sign,
                              "probability_at_one_eighth": round(float(prob), 10),
                              "arrivals": counter(rng, [prob, 1-prob])[0]})
    n_a = int(np.sum(side_a))
    readings = []
    for u, v in PULSES:
        k = (2*pi/48)*np.array([u, v])
        initial = np.where(side_a, np.exp(1j*(uv @ k))/np.sqrt(n_a), 0j)
        omega = abs(1 + np.exp(1j*k[0]) + np.exp(1j*k[1]))/2
        for t in WAITS:
            released = expm_multiply((-0.5j*t)*centered, initial)
            probabilities = abs(released)**2
            p_b = float(sum(probabilities[~side_a]))
            local = [float(probabilities[index[p]]) for p in (interior, edge)]
            forecast = float(np.sin(omega*t)**2)
            error = amplitude_bound(t, distances[interior])
            require(abs(np.sqrt(n_a*local[0]) - abs(np.sin(omega*t))) <= error + 2e-12,
                    "Regular local amplitude exceeds the geometric transfer bound")
            bins = [*local, p_b - sum(local), sum(probabilities[side_a])]
            require(abs(sum(bins)-1) < 1e-11 and min(bins) >= 0, "Incomplete load outcomes")
            readings.append({"mode": [u, v], "exposure": t,
                             "periodic_B_per_cell": round(forecast, 10),
                             "camera_probabilities": [round(float(p), 10) for p in bins],
                             "receiver_counts": counter(rng, bins)})
    return {"edges": len(edges), "owners": len(sites), "A_sites": n_a,
            "interior_B": interior, "interior_depth": distances[interior],
            "irregular_B": edge, "irregular_degree": graph.degree(edge),
            "dirac_first_amplitude_order_on_B": orders, "dirac_B_dark_at_all_times": dark,
            "interior_first_amplitude_order": first.get(index[interior]), **spectrum, "compact_control": twin_read,
            "terminal_bins": ["interior_B", "irregular_B", "other_B", "A"], "readings": readings}


def result():
    camera, charts = camera_charts()
    rng = np.random.default_rng(SEED)
    return {"aperture_sha256": APERTURE_SHA256, "manifest_sha256": camera["manifest_sha256"],
            "run": camera["run"], "center": camera["center"], "radius": camera["radius"],
            "prime": PRIME, "shots_per_bank": SHOTS, "seed": SEED, "counter_cdf_grid": GRID,
            "charts": {name: acquire(camera, chart.edges, rng) for name, chart in charts.items()}}


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--verify", action="store_true")
    args = cli.parse_args()
    records = result()
    if args.verify:
        require(matches(OUT, records), "Different neutral matter camera records")
        print("Verified both open graph spectra, exact dark sources and camera arrival records.")
    else:
        print(json.dumps(records, indent=2))
