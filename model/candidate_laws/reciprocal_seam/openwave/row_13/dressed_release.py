"""Resolve the signed electric histories of a released three-colour singlet."""

import argparse
from collections import defaultdict, deque
from decimal import Decimal, ROUND_FLOOR
from fractions import Fraction
from functools import cache
from itertools import combinations
import json
from math import acosh, exp, factorial, log, prod, sinh, sqrt
from pathlib import Path

import numpy as np
from scipy.fft import dct
from scipy.sparse import csr_matrix
from scipy.special import jv

from ...electric import swap_term
from ...particles.colour_binding import KAPPA, gateway_reflections, sign
from ..receipts import matches
from .tagged_composites import SOURCE, SOURCE_SHA256, chamber as source_chamber


HERE = Path(__file__).resolve().parent


def require(condition, message):
    if not condition:
        raise ValueError(message)


class Chamber:
    def __init__(self):
        self.owners, edges, _ = source_chamber()
        self.source = json.loads(SOURCE.read_bytes())
        self.edges = tuple(edges)
        self.adj = [set() for _ in range(36)]
        self.edge_id = {}
        for i, (a, b) in enumerate(self.edges):
            require(a < b and b not in self.adj[a], "Expected distinct ordered seams")
            self.adj[a].add(b)
            self.adj[b].add(a)
            self.edge_id[a, b] = self.edge_id[b, a] = i
        self.bridge, self.donor_bridge = self.edges[-2:]
        require(
            self.bridge == (1, 14) and self.donor_bridge == (20, 34) and len(self.edges) == 92,
            "Different release gateways",
        )
        interior = sorted(set(range(12)) - {self.bridge[0]})
        self.face = next(s for s in combinations(interior, 3) if self.is_face(s))
        generators, _ = gateway_reflections(self.adj, self.bridge[0])
        m = next(
            p
            for p in generators
            if set(p[i] for i in self.face) == set(self.face) and sign(tuple(p[i] for i in self.face)) == -1
        )
        self.mirror = tuple(m) + tuple(range(12, 36))
        require(
            all(self.mirror[self.mirror[i]] == i for i in range(36))
            and all(self.mirror[b] in self.adj[self.mirror[a]] for a, b in self.edges),
            "The full chart lacks its source reflection",
        )
        self.moves = cache(self._moves)

    def is_face(self, sites):
        return all(b in self.adj[a] for a, b in combinations(sites, 2))

    def _moves(self, sites):
        moves = []
        inside = sum(b in self.adj[a] for a, b in combinations(sites, 2))
        boundary = sum(len(self.adj[a]) for a in sites) - 2 * inside
        moves.append((sites, (2 * KAPPA + 1) * boundary + 2 * inside, None, 0))
        for i, a in enumerate(sites):
            for b in sorted(self.adj[a].difference(sites)):
                new = (*sites[:i], b, *sites[i + 1 :])
                moves.append((tuple(sorted(new)), -sign(new), self.edge_id[a, b], -1 if a < b else 1))
        return moves

    def distances(self, targets):
        """Number of one-stock vacancy hops to the closest accepted complete triple."""
        queue = deque(targets)
        distance = dict.fromkeys(targets, 0)
        while queue:
            s = queue.popleft()
            for t, _, _, _ in self.moves(s)[1:]:
                if t not in distance:
                    distance[t] = distance[s] + 1
                    queue.append(t)
        return distance


def propagate(camera, dist, order, resolved=True):
    """Keep all and only prefixes able to reach an accepted triple by this order."""
    # Each digit is one oriented edge pointer in thirds. With radix > 2*order+1,
    # distinct contrasts accessible by this cut cannot alias, including negative digits.
    bits = (2 * order + 1).bit_length()
    unit = [1 << (i * bits) for i in range(len(camera.edges))]
    amplitudes = {(camera.face, 0): 1}
    for k in range(order):
        nxt = defaultdict(int)
        for (s, word), amplitude in amplitudes.items():
            for t, weight, edge, current in camera.moves(s):
                if dist[t] <= order - k - 1:
                    step = unit[edge] * current if resolved and edge is not None else 0
                    nxt[t, word + step] += amplitude * weight
        amplitudes = {key: value for key, value in nxt.items() if value}
    return amplitudes, bits


def unpack(word, bits, edges):
    radix = 1 << bits
    readings = []
    for a, b in edges:
        digit = (word + radix // 2) % radix - radix // 2
        if digit:
            readings.append((a, b, digit))
        word = (word - digit) // radix
    require(word == 0, "Invalid high digits in field record")
    return readings


def receiver(camera, targets):
    dist = camera.distances(targets)
    floor = dist[camera.face]
    # Three identical red stocks have positive sorting character. At the
    # shortest allowed order every factor is a hop and all paths have sign (-1)^floor.
    red = {camera.face: 1}
    for k in range(floor):
        reached = defaultdict(int)
        for s, count in red.items():
            for t, _, _, _ in camera.moves(s)[1:]:
                if dist[t] == floor - k - 1:
                    reached[t] += count
        red = reached
    for order in range(floor, floor + 5):
        amplitudes, bits = propagate(camera, dist, order)
        if amplitudes:
            break
    require(bool(amplitudes), "No resolved receiver word at the tested orders")
    bare, _ = propagate(camera, dist, order, resolved=False)
    require(not bare, "The bare odd input reached the reflection-even receiver")
    norms = defaultdict(int)
    counts = defaultdict(int)
    erased = defaultdict(int)
    seen = set()
    compact = []
    for (sites, word), value in amplitudes.items():
        require(word not in seen, "Receiver triples share an electric word")
        seen.add(word)
        readings = unpack(word, bits, camera.edges)
        div = defaultdict(int)
        reflected = 0
        for a, b, delta in readings:
            div[a] += delta
            div[b] -= delta
            u, v = camera.mirror[a], camera.mirror[b]
            i = camera.edge_id[u, v]
            reflected += (delta if u < v else -delta) << (i * bits)
        require(
            all(div[p] == (p in sites) - (p in camera.face) for p in range(36)),
            "Signed word does not reproduce local material readings",
        )
        require(amplitudes.get((sites, reflected)) == -value, "The paired histories have the wrong parity")
        norms[sites] += value**2
        counts[sites] += 1
        erased[sites] += value
        compact.append((sites, readings, value))
    require(not any(erased.values()), "Coherent erasure did not reproduce the bare cancellation")
    fixed = min(norms)
    shortest = [(w, v) for s, w, v in compact if s == fixed and sum(abs(d) for _, _, d in w) == order]
    peak = max(abs(v) for _, v in shortest)
    witness = min((w, v) for w, v in shortest if abs(v) == peak)
    rows = [
        {"sites": list(s), "words": counts[s], "squared_coefficient_norm": norms[s]} for s in sorted(norms)
    ]
    # The first link at the emitting mouth and the first intra-triangle link
    # incident to the receiving mouth form a two-station parity comparison.
    parity = None
    if camera.is_face(fixed) and camera.bridge[1] in fixed:
        controls = [(0, camera.bridge[0]), (camera.bridge[1], min(set(fixed) - {camera.bridge[1]}))]
        norms_by_bits = [0] * 4
        sums_by_bits = [0] * 4
        for s, word, amplitude in compact:
            if s != fixed:
                continue
            flux = {(a, b): d for a, b, d in word}
            panel = sum((flux.get(edge, 0) % 2) << i for i, edge in enumerate(controls))
            norms_by_bits[panel] += amplitude**2
            sums_by_bits[panel] += amplitude
        parity = {
            "sites": list(fixed),
            "seams_low_bit_first": [list(e) for e in controls],
            "squared_norm_by_parity": norms_by_bits,
            "coherent_sum_by_parity": sums_by_bits,
            "character_coefficients": [
                sum((-1) ** ((i & mask).bit_count()) * v for i, v in enumerate(sums_by_bits))
                for mask in range(4)
            ],
        }
    return {
        "candidate_triples": len(targets),
        "hard_core_hop_lower_bound": floor,
        "same_colour_shortest_control": {
            "receiver_triples": len(red),
            "unsigned_histories": sum(red.values()),
        },
        "first_nonzero_power_of_2H": order,
        "resolved_words": len(amplitudes),
        "spatial_field_schmidt_rank": len(rows),
        "squared_coefficient_norm": sum(norms.values()),
        "receiver_rows": rows,
        **({"two_seam_readout": parity} if parity else {}),
    }, (fixed, *witness)


def labelled_routes(source, target, readings):
    """Count labelled shortest histories without the sorted-triple hopping sign."""
    directed = [(a, b) if delta < 0 else (b, a) for a, b, delta in readings]
    full = tuple(abs(delta) for _, _, delta in readings)

    @cache
    def visit(positions, remaining):
        if not any(remaining):
            require(tuple(sorted(positions)) == target, "Wrong labelled route terminus")
            return (1, 0) if sign(positions) == 1 else (0, 1)
        even, odd = 0, 0
        for i, (a, b) in enumerate(directed):
            if remaining[i] and a in positions and b not in positions:
                taken = list(remaining)
                taken[i] -= 1
                arrived = tuple(b if p == a else p for p in positions)
                e, o = visit(arrived, tuple(taken))
                even += e
                odd += o
        return even, odd

    return visit(source, full)


def finite_exposure(camera, readings, value, order):
    # Subtracting a scalar changes only the overall phase. The absolute row sum
    # of the shifted matrix also bounds arbitrary unsigned history prefixes.
    shift = 114
    twice_bound = max(
        abs(terms[0][1] - 2 * shift) + len(terms) - 1
        for s in combinations(range(36), 3)
        for terms in [camera.moves(s)]
    )
    bound = Fraction(twice_bound, 2)
    counts = [abs(delta) for _, _, delta in readings]
    require(sum(counts) == order and order % 2 == 0, "The chosen term must use only required hops")
    arrangements = factorial(order) // prod(factorial(n) for n in counts)
    t = Fraction(1, 8192)
    x = t * bound
    # The real part skips all odd powers. Beyond the leading term its tail
    # is bounded using cosh(x)-1 <= x^2/(2(1-x^2/12)).
    require(x * x < 12, "Invalid tail enclosure")
    error = arrangements * x * x / (2 * (1 - x * x / 12))
    amplitude = (t / 2) ** order * (abs(value) - error) / factorial(order)
    require(amplitude > 0, "The leading witness is not isolated at this exposure")
    return {
        "material_scalar_shift": shift,
        "shifted_absolute_row_sum_bound": str(bound),
        "distinguished_hop_orderings_bound": arrangements,
        "exposure": str(t),
        "joint_probability_lower_bound": str(amplitude**2),
    }


def character_pilot(camera):
    """Integrate receiver probabilities over the characters of the sharp seam registers."""
    exposures, samples, seed = (4, 16), 48, 20261204513
    states = list(combinations(range(36), 3))
    index = {s: i for i, s in enumerate(states)}
    complete = np.array([i for i, s in enumerate(states) if all(12 <= x < 24 for x in s)])
    triangular = np.array([i for i in complete if camera.is_face(states[i])])
    lo, span = 114, 39
    # A row s and column t mean a hop t -> s. Its current reverses the move
    # listed at s, so exp(i*listed_current*theta) is exp(-i*actual_current*theta).
    indices, pointers, weights, shifts = [], [0], [], []
    for s in states:
        terms = camera.moves(s)
        require(abs(terms[0][1] - 2 * lo) + len(terms) - 1 <= 2 * span, "Changed spectral bound")
        for t, value, edge, current in terms:
            indices.append(index[t])
            weights.append((value - 2 * lo if edge is None else value) / (2 * span))
            shifts.append(0 if edge is None else current * (edge + 1))
        pointers.append(len(weights))
    shifts = np.asarray(shifts, dtype=int)
    weights = np.asarray(weights)
    matrix = csr_matrix(
        (np.empty(len(weights), dtype=complex), indices, pointers), shape=(len(states), len(states))
    )
    z = span * np.asarray(exposures)
    # A three-port connected open chain on degree-five sites has energy
    # 11*(8+1/2)+2 = 95.5. Use unit Gaussian width in the same meter.
    centre, width = 95.5, 1
    cutoff, free_cutoff, filter_seed = 1450, 769, 202612041309
    k = np.arange(cutoff + 1)
    coeff = jv(k[:, None], z[None, :]) * ((2 - (k == 0)) * (-1j) ** k)[:, None]
    tails = [1.06e-28] * 2
    eta = acosh((free_cutoff + 1) / max(z))
    require(
        2 * exp(max(z) * sinh(eta) - (free_cutoff + 1) * eta) / (1 - exp(-eta)) < min(tails),
        "Insufficient propagator enclosure",
    )
    nodes = 4096
    x = span * np.cos((np.arange(nodes) + 0.5) * np.pi / nodes)
    smooth = np.exp(-(((x + lo - centre) / width) ** 2))
    held_flight = smooth[:, None] * np.exp(-1j * x[:, None] * np.array([0, 16]))
    filtered_coeff = dct(held_flight, type=2, axis=0)[: cutoff + 1] / nodes
    filtered_coeff[0] /= 2
    coeff = np.column_stack((coeff, filtered_coeff))
    # Interpolation aliasing contributes at most one more copy of the omitted
    # coefficient tail. Bound the analytic function on a Bernstein ellipse.
    eta = 0.23
    for t in (0, 16):
        y = span * sinh(eta)
        tails.append(4 * exp((y / width) ** 2 + t * y - (cutoff + 1) * eta) / (1 - exp(-eta)))
    require(max(tails[2:]) < 1e-44, "Insufficient filter enclosure")
    sample_sets = []
    for bank_seed, series in ((seed, coeff[: free_cutoff + 1, :2]), (filter_seed, coeff[:, 2:])):
        rng = np.random.default_rng(bank_seed)
        records = []
        for _ in range(samples):
            angles = rng.uniform(-np.pi, np.pi, len(camera.edges))
            phases = np.exp(1j * angles)
            matrix.data[:] = weights * np.r_[1, phases, phases[::-1].conj()][shifts]
            previous = np.zeros(len(states), dtype=complex)
            previous[index[camera.face]] = 1
            present = matrix @ previous
            amplitudes = series[0, :, None] * previous[complete] + series[1, :, None] * present[complete]
            for coeff_at_order in series[2:]:
                previous, present = present, 2 * (matrix @ present) - previous
                amplitudes += coeff_at_order[:, None] * present[complete]
            probabilities = np.abs(amplitudes) ** 2
            records.append(
                [probabilities.sum(axis=1), probabilities[:, np.isin(complete, triangular)].sum(axis=1)]
            )
        sample_sets.append(np.asarray(records))
    data = np.concatenate(sample_sets, axis=2)
    # Two-sided DKW, with Bonferroni across the two times and two receivers.
    epsilon = sqrt(log(2 * 4 / 0.01) / (2 * samples))

    def lower_limit(obs, digits=6):
        levels = np.sort(obs)
        lower = np.diff(np.r_[0, levels]) @ np.maximum((samples - np.arange(samples)) / samples - epsilon, 0)
        lower = Decimal.from_float(max(0.0, float(lower)))
        return float(lower.quantize(Decimal(1).scaleb(lower.adjusted() + 1 - digits), rounding=ROUND_FLOOR))

    prob, filtered = {}, {}
    for detector, values in zip(("complete", "triangular"), data.transpose(1, 2, 0), strict=True):
        panels = []
        for t, obs, tail in zip(exposures, values[:2], tails[:2], strict=True):
            # Integrate max(empirical survival - epsilon, 0) over the positive values.
            panels.append(
                {
                    "exposure": t,
                    "mean": float(f"{np.mean(obs):.7g}"),
                    "monte_carlo_standard_error": float(f"{np.std(obs, ddof=1) / sqrt(samples):.7g}"),
                    "simultaneous_99_percent_lower": lower_limit(np.maximum(np.sqrt(obs) - tail, 0) ** 2),
                }
            )
        prob[detector] = panels
        initial, arrival = values[2:]
        # All E >= 104 contributions to either filtered arm have vector norm
        # bounded by the supremum of the filter there. A balanced comparison pays a second
        # such term before its factor 1/2 in amplitude.
        leakage = exp(-(((104 - centre) / width) ** 2))
        low = np.maximum(0, np.sqrt(arrival) - leakage - tails[3]) ** 2
        change = (
            np.maximum(0, np.abs(np.sqrt(arrival) - np.sqrt(initial)) - 2 * leakage - tails[2] - tails[3])
            ** 2
            / 4
        )
        filtered[detector] = {
            "smooth_filter_joint_means_t0_t16": [float(f"{np.mean(v):.3g}") for v in (initial, arrival)],
            "mean_standard_errors": [
                float(f"{np.std(v, ddof=1) / sqrt(samples):.3g}") for v in (initial, arrival)
            ],
            "below_threshold_joint_t16_lower_99": lower_limit(low, 3),
            "below_threshold_balanced_release_minus_hold_lower_99": lower_limit(change, 3),
        }
    return {
        "characters": samples,
        "seed": seed,
        "seam_angles": len(camera.edges),
        "independent_cycles": len(camera.edges) - len(camera.adj) + 1,
        "chebyshev_cutoff": free_cutoff,
        "maximum_series_tail_below": 1.06e-28,
        "dkw_cdf_radius": round(epsilon, 9),
        "first_character_complete_then_triangular": [[float(f"{p:.7g}") for p in row[:2]] for row in data[0]],
        "receiver_probabilities": prob,
        "filtered_below_breakup": {
            "gaussian_centre": centre,
            "gaussian_width": width,
            "cosine_nodes": nodes,
            "held_character_seed": filter_seed,
            "chebyshev_cutoff": cutoff,
            "independent_pair_plus_single_floor": 104,
            "series_and_alias_tail_below": 1e-44,
            "first_character_complete_then_triangular_t0_t16": [
                [float(f"{p:.3g}") for p in row[2:]] for row in data[0]
            ],
            "receivers": filtered,
        },
    }


def report():
    chamber = Chamber()
    # The canonical pointer uses the change in outward flux at the smaller endpoint.
    for colour in (1, 2, 3):
        require(
            swap_term(colour, 0, 0).flux == -1 and swap_term(0, colour, 0).flux == 1,
            "Incorrect native colour current",
        )
    targets = list(combinations(range(12, 24), 3))
    complete, _ = receiver(chamber, targets)
    triangular, (sites, readings, value) = receiver(chamber, [s for s in targets if chamber.is_face(s)])
    order = triangular["first_nonzero_power_of_2H"]
    require(
        order == sum(abs(delta) for _, _, delta in readings), "There could be idle or reverse witness hops"
    )
    even, odd = labelled_routes(chamber.face, sites, readings)
    require((-1) ** order * (even - odd) == value, "Independent six-label route counts disagree")
    # Any first gateway crossing empties its source mouth. At that cut the
    # travelling stock has no occupied source-side neighbour.
    first_splits = []
    a, b = chamber.bridge
    for pair in combinations(sorted(set(range(12)) - {a}), 2):
        original = tuple(sorted((*pair, a)))
        connected = sum(v in chamber.adj[u] for u, v in combinations(original, 2)) >= 2
        if connected:
            require(all(p not in chamber.adj[b] for p in pair), "Unexpected connected first crossing")
            first_splits.append(original)
    return {
        "run": chamber.source["run"],
        "native_manifest_sha256": chamber.source["native_manifest_sha256"],
        "row12_geometry_sha256": SOURCE_SHA256,
        "owners": chamber.owners,
        "gateways": [list(chamber.bridge), list(chamber.donor_bridge)],
        "source_face": list(chamber.face),
        "source_cell_reflection": list(chamber.mirror[:12]),
        "connected_first_crossing_inputs": len(first_splits),
        "connected_first_crossing_outputs": 0,
        "complete_receiver": complete,
        "triangular_receiver": triangular,
        "sharp_field_pilot": character_pilot(chamber),
        "triangular_witness": {
            "sites": list(sites),
            "signed_word": [list(w) for w in readings],
            "even_assignments": even,
            "odd_assignments": odd,
            "matrix_element_of_2H_power": value,
            "finite_exposure": finite_exposure(chamber, readings, value, order),
        },
    }


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--verify", action="store_true")
    args = cli.parse_args()
    result = report()
    if args.verify:
        require(matches(HERE / "dressed-release.json", result), "Different three-colour release")
        print("Verified the signed-current release and its complete and triangular receiver ranks.")
    else:
        print(json.dumps(result, indent=2))
