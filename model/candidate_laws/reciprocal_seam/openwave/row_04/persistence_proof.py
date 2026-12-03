"""Time-averaged electric readouts after native sharp weak-pair births."""

import argparse
from collections import defaultdict, deque
from fractions import Fraction
from hashlib import sha256
import json
from math import ceil, isqrt

import numpy as np
from sympy import SparseMatrix

from ...electric import CHARGE_THIRDS, SHARP_STOCKS, repair_terms
from ..receipts import matches
from .phase_domain import APERTURE_SHA256, HERE, enrolled_hexagons, require


SAMPLES = 8


def face_edges(face):
    return tuple(tuple(sorted((a, b))) for a, b in zip(face, face[1:] + face[:1], strict=True))


class FaceResponse:
    """Exact response of all enrolled face modes to unit seam currents."""

    def __init__(self, faces):
        self.faces = faces
        self.incidence = defaultdict(list)
        gram = np.zeros((len(faces), len(faces)), dtype=np.int64)
        for i, face in enumerate(faces):
            for a, b in zip(face, face[1:] + face[:1], strict=True):
                self.incidence[tuple(sorted((a, b)))].append((i, 1 if a < b else -1))
        for signs in self.incidence.values():
            for i, sign in signs:
                for j, other in signs:
                    gram[i, j] += sign * other
        self.upper = int(abs(gram).sum(axis=1).max())
        require(self.upper <= 12, "Uncertified energy bound")
        # A singular face Gram has no such inverse. This certificate applies
        # to charts whose enrolled face boundaries are independent.
        numerator, denominator = SparseMatrix(gram.tolist()).to_DM().inv_den(method="rref")
        self.denominator = int(denominator)
        self.numerator = np.array([[int(n) for n in row] for row in numerator.to_Matrix().tolist()],
                                  dtype=object)
        self.gram = gram
        require(np.array_equal(gram.astype(object) @ self.numerator,
                               self.denominator * np.eye(len(faces), dtype=object)),
                "Unverified rational inverse")
        inverse_row_bound = Fraction(max(sum(abs(n) for n in row) for row in self.numerator),
                                     abs(self.denominator))
        self.lower = Fraction(1, ceil(inverse_row_bound))

    def recovery(self, edge):
        """Numerator of (CᵀC)⁻¹Cᵀ applied to a unit edge word."""
        column = np.zeros(len(self.faces), dtype=object)
        for i, sign in self.incidence.get(edge, ()):
            column += sign * self.numerator[:, i]
        return column

    def edge_read(self, edge, face_word):
        return sum(sign * face_word[i] for i, sign in self.incidence.get(edge, ()))

    def stationary(self, source, receiver):
        return Fraction(int(source == receiver)) - Fraction(
            self.edge_read(receiver, self.recovery(source)), self.denominator)

    def finite_mean(self, source, receiver):
        """Exact first eight electric readings and the last magnetic word."""
        curl = np.zeros(len(self.faces), dtype=np.int64)
        for i, sign in self.incidence.get(source, ()):
            curl[i] = sign
        # At time n, E_n = source + C z_n. Both z and B are stored
        # as integer numerators over 9**n. With Gram row sum <= 12, the
        # max norm of (z, B, scale) grows by at most 48 per integer step.
        require(48 ** SAMPLES <= np.iinfo(np.int64).max, "Integer recurrence may overflow")
        z = np.zeros_like(curl)
        magnetic = np.zeros_like(curl)
        scale = 1
        total = Fraction()
        for _ in range(SAMPLES):
            total += int(source == receiver) + Fraction(int(self.edge_read(receiver, z)), scale)
            kick = 3 * magnetic - (scale * curl + self.gram @ z)
            z = 9 * z + kick
            magnetic = 3 * kick
            scale *= 9
        return total / SAMPLES, magnetic.astype(object), scale

    def witness(self, source):
        touched = self.incidence.get(source, ())
        if touched:
            face = self.faces[touched[0][0]]
            receiver = min(edge for edge in face_edges(face) if set(source).isdisjoint(edge))
        else:
            receiver = source
        limit = self.stationary(source, receiver)
        mean, magnetic, scale = self.finite_mean(source, receiver)
        row = self.recovery(receiver)
        identity = Fraction(-3 * int(row @ magnetic), self.denominator * scale * SAMPLES)
        require(mean - limit == identity, "The mean violates the magnetic endpoint identity")
        electric_energy = 1 - self.stationary(source, source)
        row_norm_sq = Fraction(int(row @ row), self.denominator ** 2)
        # Completing the square gives ||B_T||² <= Q/(1-12/36).
        error_constant_sq = Fraction(27, 2) * electric_energy * row_norm_sq
        require((SAMPLES * (mean - limit)) ** 2 <= error_constant_sq, "Mean error exceeds bound")
        sign_after = sliding_sign_after = None
        if limit:
            ratio = error_constant_sq / (limit * limit)
            sign_after = isqrt(ratio.numerator // ratio.denominator) + 1
            sliding_sign_after = isqrt((4 * ratio.numerator) // ratio.denominator) + 1
        return {
            "receiver": list(receiver), "disjoint": receiver != source,
            "limit": str(limit), "mean_first_eight": str(mean),
            "squared_error_constant": str(error_constant_sq), "sign_for_all_T_at_least": sign_after,
            "sign_at_any_start_for_all_T_at_least": sliding_sign_after,
        }


def graph_components(neighbors):
    unseen = set(neighbors)
    count = 0
    while unseen:
        frontier = {unseen.pop()}
        count += 1
        while frontier:
            adjacent = {b for a in frontier for b in neighbors[a]} & unseen
            unseen.difference_update(adjacent)
            frontier = adjacent
    return count


def local_floor(source, neighbors):
    """Least squared difference consistent with both endpoint cut readings."""
    a, b = source
    degree_a, degree_b = len(neighbors[a]), len(neighbors[b])
    require(b in neighbors[a] and a in neighbors[b], "Missing shared source seam")
    determinant = degree_a * degree_b - 1
    if determinant:
        potential_a = Fraction(degree_b - 1, determinant)
        potential_b = Fraction(1 - degree_a, determinant)
    else:
        # A two-site component has one independent equation, e_ab = 1.
        potential_a, potential_b = Fraction(1), Fraction(0)
    potential = {a: potential_a, b: potential_b}
    touching = {tuple(sorted((p, q))) for p in source for q in neighbors[p]}
    minimum = {(p, q): potential.get(p, 0) - potential.get(q, 0) for p, q in touching}
    cuts = [sum(minimum[tuple(sorted((p, q)))] * (1 if p < q else -1)
                for q in neighbors[p]) for p in source]
    norm_sq = sum(x * x for x in minimum.values())
    require(cuts == [1, -1] and potential_a - potential_b == norm_sq,
            "The local quadratic minimum lacks its primal or dual certificate")
    return {"endpoint_degrees": [degree_a, degree_b], "touching_seams": len(touching),
            "squared_contrast_floor": str(norm_sq), "summed_variance_floor": str(norm_sq / 4)}


def unfilled_cycle(neighbors, response):
    """Find a unit circulating control with a seam outside all enrolled faces."""
    for a in sorted(neighbors):
        for b in sorted(neighbors[a]):
            if a >= b or (a, b) in response.incidence:
                continue
            queue = deque([b])
            parent = {b: None}
            while queue and a not in parent:
                node = queue.popleft()
                for peer in sorted(neighbors[node]):
                    if peer in parent or (node == b and peer == a):
                        continue
                    parent[peer] = node
                    queue.append(peer)
            if a in parent:
                path = [a]
                while path[-1] != b:
                    path.append(parent[path[-1]])
                # The closing edge b -> a points against its registered orientation.
                return {"cycle": path, "reader": [a, b], "all_tick_contrast": -1}
    raise ValueError("No unfilled circulating control with a face-free reader")


def report():
    raw = (HERE / "phase-aperture.json").read_bytes()
    require(sha256(raw).hexdigest() == APERTURE_SHA256, "Different Level 202 camera")
    camera = json.loads(raw)
    neighbors = {site: set() for site, _ in camera["sites"]}
    births = []
    for a, b, rank, first, second, _ in camera["gateways"]:
        if rank is None:
            continue
        neighbors[a].add(b)
        neighbors[b].add(a)
        if first >> 4 == 1:
            terms = repair_terms(SHARP_STOCKS[first & 3], SHARP_STOCKS[second & 3])
            flux = defaultdict(set)
            probabilities = defaultdict(Fraction)
            for term in terms:
                charge = CHARGE_THIRDS[term.left]
                flux[charge].add(term.flux)
                probabilities[charge] += Fraction(abs(term.amplitude) ** 2)
            require(set(flux) == {-3, 0} and len(flux[0]) == len(flux[-3]) == 1
                    and next(iter(flux[0])) - next(iter(flux[-3])) == 3,
                    "The alternatives do not produce the unit directed electric difference")
            require(probabilities == {-3: Fraction(1, 2), 0: Fraction(1, 2)},
                    "The sharp branches do not have equal Born weight")
            births.append(((a, b), rank))
    response = FaceResponse(enrolled_hexagons(neighbors))
    records = [{"source": list(source), "rank": rank, **response.witness(source),
                "local_contrast": local_floor(source, neighbors)}
               for source, rank in sorted(births)]
    components = graph_components(neighbors)
    edges = sum(map(len, neighbors.values())) // 2
    return {
        "aperture_sha256": APERTURE_SHA256, "sites": len(neighbors), "enrolled_seams": edges,
        "connected_components": components, "independent_faces": len(response.faces),
        "harmonic_dimension": edges - len(neighbors) + components - len(response.faces),
        "gram_lower_eigenvalue_bound": str(response.lower), "gram_max_absolute_row_sum": response.upper,
        "equal_charge_circulation_control": unfilled_cycle(neighbors, response), "births": records,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    result = report()
    if args.verify:
        require(matches(HERE / "persistence_proof.json", result), "Different mean-field receipt")
        print(f"{len(result['births'])} birth comparisons on {result['independent_faces']} faces")
    else:
        print(json.dumps(result, indent=2))
