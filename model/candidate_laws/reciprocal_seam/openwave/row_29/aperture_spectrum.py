"""Exact frequency and step-size tests on two apertures of the released electric camera."""

from collections import defaultdict
from fractions import Fraction
from hashlib import sha256
import json

import networkx as nx
import numpy as np
from scipy.sparse import csr_matrix
from sympy import Matrix

from ..row_04.phase_domain import HERE, enrolled_hexagons, require
from .finite_pulse import edge, sides
from ...electric import ElectricField


PRIME = 65521


def boundary(edges, faces):
    index = {seam: i for i, seam in enumerate(edges)}
    matrix = np.zeros((len(edges), len(faces)), dtype=np.int64)
    for j, face in enumerate(faces):
        for a, b in sides(face):
            matrix[index[edge(a, b)], j] = 1 if a < b else -1
    return matrix


def two_face_openings(chart):
    """Open each intact hexagon and each intact exterior of two adjacent elementary hexagons."""
    raw = json.loads((HERE / "phase-aperture.json").read_bytes())
    possible = nx.Graph()
    possible.add_nodes_from(chart.sites)
    possible.add_edges_from(r[:2] for r in raw["gateways"])
    basic = enrolled_hexagons({p: set(peers) for p, peers in possible.adj.items()})
    elementary = {f: i for i, f in enumerate(basic)}
    rings = list(chart.faces)
    constituents = [(elementary[f],) for f in rings]
    seams = [set(edge(a, b) for a, b in sides(face)) for face in basic]
    by_edge = defaultdict(list)
    for i, rim in enumerate(seams):
        for seam in rim:
            by_edge[seam].append(i)
    active = set(chart.edges)
    for _, ids in sorted(by_edge.items()):
        require(len(ids) <= 2, "Overlapping elementary cells at this gateway")
        if len(ids) == 1:
            continue
        i, j = ids
        exterior = seams[i] ^ seams[j]
        if exterior <= active:
            graph = nx.from_edgelist(sorted(exterior))
            first = min(graph)
            p, q = first, min(graph[first])
            ring = [p]
            while q != first:
                ring.append(q)
                p, q = q, next(v for v in graph[q] if v != p)
            require(len(ring) == len(set(ring)) == len(exterior) == 10, "Joined perimeter is not simple")
            rings.append(tuple(ring))
            constituents.append((i, j))
    # Orient all the primitive cells consistently. The sum of adjacent boundaries
    # cancels their shared seam, even when that seam was withheld from the opening.
    all_edges = sorted(by_edge)
    base = boundary(all_edges, basic)
    gram = base.T @ base
    np.fill_diagonal(gram, 0)
    signs = {}
    for start in range(len(basic)):
        if start in signs:
            continue
        signs[start] = 1
        pending = [start]
        while pending:
            i = pending.pop()
            for j in np.flatnonzero(gram[i]):
                sign = -signs[i] * int(gram[i, j])
                require(abs(sign) == 1, "Invalid shared boundary")
                if j not in signs:
                    signs[j] = sign
                    pending.append(j)
                require(signs[j] == sign, "Primitive hexagons cannot be oriented together")
    joined = boundary(all_edges, rings)
    for j, basis in enumerate(constituents):
        attached = sum(signs[i] * base[:, i] for i in basis)
        require(np.array_equal(joined[:, j], attached) or np.array_equal(joined[:, j], -attached),
                "Joined circulation differs from the native elementary boundaries")
    return rings, constituents


def rank_ceiling(constituents):
    """Rank of coefficient columns e_i or e_i+e_j in the oriented primitive cells."""
    pairs = nx.Graph()
    anchored = set()
    for part in constituents:
        pairs.add_nodes_from(part)
        if len(part) == 1:
            anchored.add(part[0])
        else:
            pairs.add_edge(*part)
    # A left-kernel value alternates in sign on a connected group. A singleton
    # column or an odd cycle forces the whole group to vanish.
    nullity = sum(not bool(group & anchored) and nx.is_bipartite(pairs.subgraph(group))
                  for group in nx.connected_components(pairs))
    return len(pairs) - nullity


def cyclic_rank(gram, limit):
    """Lower bound on distinct positive eigenvalues from integral Krylov columns modulo a prime."""
    n = len(gram)
    sparse = csr_matrix(gram)
    probe = [int.from_bytes(sha256(f"wave polarization {i}".encode()).digest()[:4], "big") % PRIME
             for i in range(n)]
    v = (sparse @ np.array(probe, dtype=np.int64)) % PRIME
    cols = np.empty((n, limit), dtype=np.int64)
    for j in range(limit):
        cols[:, j] = v
        v = (sparse @ v) % PRIME
    pivots = 0
    for j in range(limit):
        nz = np.flatnonzero(cols[pivots:, j])
        if not len(nz):
            break  # A dependent Krylov vector makes every later vector dependent.
        i = pivots + int(nz[0])
        cols[[pivots, i]] = cols[[i, pivots]]
        row = cols[pivots] * pow(int(cols[pivots, j]), -1, PRIME) % PRIME
        cols[pivots + 1:] = (cols[pivots + 1:] - cols[pivots + 1:, j, None] * row) % PRIME
        pivots += 1
    return pivots


def spectral_aperture(edges, faces, constituents):
    c = boundary(edges, faces)
    gram = c.T @ c
    groups = sorted((sorted(g) for g in nx.connected_components(nx.from_numpy_array(gram))),
                    key=lambda g: (-len(g), g[0]))
    spectra = []
    for group in groups:
        upper = rank_ceiling([constituents[i] for i in group])
        sub = gram[np.ix_(group, group)]
        distinct = cyclic_rank(sub, upper)
        repeated = []
        if distinct < upper:
            # Resolve the exceptions exactly over Q; a deficient modular probe alone
            # would give no upper bound on the number of frequencies.
            poly = Matrix(sub).charpoly().as_poly()
            factors = poly.factor_list()[1]
            for f, m in factors:
                if m > 1 and f.TC() != 0:
                    repeated.append({"coefficients": list(map(int, f.all_coeffs())), "multiplicity": m})
            nonzero = [(f.degree(), m) for f, m in factors if f.TC() != 0]
            require(sum(d*m for d, m in nonzero) == upper and sum(d for d, _ in nonzero) == distinct,
                    "Cyclic certificate and rational frequencies disagree")
        spectra.append({"faces": len(group), "first_face": group[0], "positive_rank_upper": upper,
                        "distinct_positive_lower": distinct, "repeated_factors": repeated})
    total_rank = sum(c["positive_rank_upper"] for c in spectra)
    distinct = cyclic_rank(gram, total_rank)
    multiplicities = {1: total_rank}
    repeated = []
    if distinct < total_rank:
        # Shared frequencies in different receiver components count only once.
        joint = None
        for group in groups:
            p = Matrix(gram[np.ix_(group, group)]).charpoly().as_poly()
            joint = p if joint is None else joint * p
        parts = joint.sqf_list()[1]
        multiplicities = {m: f.degree() - int(f.TC() == 0) for f, m in parts}
        repeated = [{"coefficients": list(map(int, f.all_coeffs())), "multiplicity": m} for f, m in parts if m > 1]
        require(sum(multiplicities.values()) == distinct and
                sum(m * n for m, n in multiplicities.items()) == total_rank,
                "Full-aperture rational spectrum differs from the cyclic probe")
    # For B_{t+2}=(2-h²K) B_{t+1}-B_t, stable oscillators need 0<h²λ<4.
    # A Gershgorin norm for K³ bounds every positive λ; an integral trial vector
    # gives a lower Rayleigh bound. All products use int64 within the checked bound.
    norm = int(abs(gram).sum(axis=1).max())
    require(norm**3 * len(faces) < np.iinfo(np.int64).max, "Spectral certificate exceeds integer range")
    k2 = gram @ gram
    k3 = k2 @ gram
    diag2, diag3 = k2.diagonal(), k3.diagonal()
    i = max(range(len(faces)), key=lambda j: Fraction(int(diag3[j]), int(diag2[j])))
    trial = gram[:, i]
    signal = c @ trial
    curvature = gram @ trial
    native = []
    for h in (Fraction(1, 3), Fraction(1, 4)):
        # A sharp signed field preparation tests the step bound through actual face
        # and seam readings on the registered opening.
        field = ElectricField(edges, {e: int(v) for e, v in zip(edges, signal, strict=True)}, faces=faces)
        require(not any(field.divergence().values()), "Nonzero source on the step-size trial")
        field.step(h)
        native_b = [field._magnetic[tuple(f)] for f in faces]
        require(native_b == [-h*int(v) for v in curvature], "Trial magnetic curvature differs on native faces")
        expected = signal - h*h * (c @ curvature)
        require(all(field.read(*seam) == v for seam, v in zip(edges, expected, strict=True)),
                "Trial electric curvature differs from signed native seam words")
        require(sum(int(x)*b for x, b in zip(trial, native_b, strict=True)) == -h * int(diag3[i]),
                "Native Rayleigh measurement differs from the step-size certificate")
        native.append({"step": str(h), "trial_face_magnetic": str(native_b[i])})
    return {"opened_faces": len(faces), "components": spectra, "distinct_positive_gram_eigenvalues": distinct,
            "positive_gram_eigenvalue_count_by_multiplicity": {str(m): n for m, n in multiplicities.items()},
            "repeated_factors_on_full_aperture": repeated,
            "step_control": {"maximum_absolute_row_sum_K3": int(abs(k3).sum(axis=1).max()),
                             "rayleigh_trial_face": i, "rayleigh_numerator": int(diag3[i]),
                             "rayleigh_denominator": int(diag2[i]), "native_trials": native}}


def spectrum(chart):
    faces, constituents = two_face_openings(chart)
    small = len(chart.faces)
    return {"rank_prime": PRIME, "six_seams": spectral_aperture(chart.edges, faces[:small], constituents[:small]),
            "six_and_ten_seams": spectral_aperture(chart.edges, faces, constituents)}
