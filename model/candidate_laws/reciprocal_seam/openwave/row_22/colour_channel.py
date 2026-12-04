"""Compare mobile colour sectors on the three-cell Level 202 separation chamber."""

import argparse
from collections import Counter, defaultdict, deque
from fractions import Fraction
from hashlib import sha256
from itertools import permutations, product
import json
from pathlib import Path

import numpy as np
from scipy.sparse import coo_matrix, eye, kron
from scipy.sparse.linalg import eigsh, splu
import sympy as sp

from ...electric import swap_term
from ...particles.colour_binding import KAPPA
from ..receipts import matches
from ..row_04.phase_domain import require
from ..row_12.blind_endpoint_selection import REGISTRY


HERE = Path(__file__).resolve().parent
SOURCE = HERE.parent / "row_12/colour_string_tests"
INPUT_SHA256 = "c42bc001873a865d964048336c51c8ece1d0c9e4643555ef655bc2333dc86a8c"


def source():
    raw = (SOURCE / "separation-work.json").read_bytes()
    require(sha256(raw).hexdigest() == INPUT_SHA256, "Different three-cell chamber")
    data = json.loads(raw)
    witness = (SOURCE.parent / "winding-colour-readout.json").read_bytes()
    require(data["native_manifest_sha256"] == REGISTRY and data["winding_readout_sha256"] == sha256(witness).hexdigest(),
            "Different release or delivery")
    return data


def tensor_lines():
    """Resolve the two octets in the full colour-word basis, from reversibly exchanged labels."""
    words = list(product((1, 2, 3), repeat=3))
    identity = sp.eye(len(words))
    swaps = []
    for i, j in ((0, 1), (0, 2)):
        swap = sp.zeros(len(words))
        for col, word in enumerate(words):
            term = swap_term(word[i], word[j], 7)
            require(term.flux == 7 and term.amplitude == 1, "An equal-charge swap wrote the field")
            permuted = list(word)
            permuted[i], permuted[j] = term.left, term.right
            swap[words.index(tuple(permuted)), col] = 1
        swaps.append(swap)
    ab, ac = swaps
    permutations_ = (identity, ab, ac, ab * ac * ab, ab * ac, ac * ab)
    symmetric = sum(permutations_, sp.zeros(len(words))) / 6
    singlet = (identity - ab - ac - ab * ac * ab + ab * ac + ac * ab) / 6
    octet = identity - symmetric - singlet
    fixed_odd = (identity - ab) / 2
    prepared = fixed_odd - singlet
    require(singlet.trace() == 1 and octet.trace() == 16 and prepared.trace() == 8,
            "Incorrect colour multiplicities")
    contact = fixed_odd + (identity - ac) / 2
    upper = octet * (contact - identity / 2) * octet
    lower = octet - upper
    for line, energy in ((singlet, 2), (lower, sp.Rational(1, 2)), (upper, sp.Rational(3, 2))):
        require(line * line == line and contact * line == energy * line, "Incorrect contact projector")
    weights = [(line * prepared).trace() / prepared.trace() for line in (lower, upper)]
    require(weights == [sp.Rational(1, 4), sp.Rational(3, 4)] and fixed_odd * prepared == prepared,
            "Unmatched antisymmetric preparation")
    # The AB and AC seams belong to the chamber at contact. Swapping AC before
    # an AB parity read implements the BC read, even without a direct BC seam.
    bc = ac * ab * ac
    bc_odd = (identity - bc) / 2
    cycle = ab * ac
    zero_phase = (identity + cycle + cycle**2) / 3
    require(zero_phase * prepared == sp.zeros(len(words)) and zero_phase * singlet == singlet
            and octet * bc_odd == lower and octet * (identity - bc_odd) == upper,
            "The cycle and the booked parity read do not distinguish the lines")
    return {"singlet": "2", "octet_lines": ["1/2", "3/2"], "octet_weights": list(map(str, weights)),
            "noncontact_both_matched_lines": "1", "cycle_zero_phase_singlet_octet": ["1", "0"],
            "bc_odd_given_singlet_octet": ["1", str(weights[0])]}


class Chamber:
    def __init__(self, data):
        self.edges = [tuple(e) for e in data["edges"]]
        self.fixed, self.second = data["fixed_colour_sites_conjugate"]
        self.lower = data["fixed_lower_site_conjugate"]
        self.mobile = tuple(range(12, 36))
        self.states = list(permutations(self.mobile, 2))
        self.index = {s: i for i, s in enumerate(self.states)}
        self.neighbors = [set() for _ in range(36)]
        for a, b in self.edges:
            self.neighbors[a].add(b)
            self.neighbors[b].add(a)
        contacts = self.neighbors[self.fixed].intersection(self.mobile)
        require(len(contacts) == 1 and self.neighbors[self.second].isdisjoint(self.mobile)
                and self.second in self.neighbors[self.fixed], "Different colour contacts")
        self.contact, = contacts
        self.routes = {self.fixed: [self.fixed]}
        frontier = deque([self.fixed])
        while frontier:
            p = frontier.popleft()
            for q in sorted(self.neighbors[p] - self.routes.keys()):
                self.routes[q] = [*self.routes[p], q]
                frontier.append(q)
        self.initial_upper = data["original_booked_home_donor_sites"][1]

    def stage(self, site):
        path = self.routes[site][1:]
        require(path[0] == self.contact, "Destination misses the original gateway")
        upper = self.initial_upper
        for a, b in zip(path, path[1:]):
            if b == upper:
                upper = a
        return site, upper

    def operators(self):
        """Four times the material meter, projected to the fixed source positions only."""
        common, destinations = [], []
        fixed = {self.fixed, self.second, self.lower}
        for i, (colour, upper) in enumerate(self.states):
            ports = {self.fixed, self.second, colour}
            occupied = fixed | {colour, upper}
            diag = 0
            for a, b in self.edges:
                count = int(a in occupied) + int(b in occupied)
                if count == 1:
                    diag += 4 * KAPPA + 2
                elif count == 2 and not (a in ports and b in ports):
                    diag += 2
            common.append(diag)
            for new in self.neighbors[colour].intersection(self.mobile):
                destinations.append((i, self.index[new, colour if new == upper else upper]))
            for new in self.neighbors[upper].intersection(self.mobile) - {colour}:
                destinations.append((i, self.index[colour, new]))

        def assemble(n, entries):
            row, col, values = zip(*entries)
            return coo_matrix((values, (row, col)), shape=(n, n), dtype=np.int64).tocsr()

        singlet = [(i, j, -2) for i, j in destinations]
        octet = [(2 * i + k, 2 * j + k, -2) for i, j in destinations for k in (0, 1)]
        for i, ((colour, _), base) in enumerate(zip(self.states, common, strict=True)):
            touching = int(colour == self.contact)
            singlet.append((i, i, base + 4 + 4 * touching))
            # Standard S3 representation in the (-,+) eigenbasis of the fixed-pair swap.
            # Basis norms sqrt(2), sqrt(6) keep the octet matrix integral.
            a, b = 2 * i, 2 * i + 1
            octet.extend(((a, a, base + 4 + touching), (b, b, base + 3 * touching)))
            if touching:
                octet.extend(((a, b, -3), (b, a, -1)))
        return assemble(len(self.states), singlet), assemble(2 * len(self.states), octet)

    def shortest_read(self, start):
        """Group shortest deliveries by the material words and signed electric records at contact."""
        distance = {p:len(path) - 2 for p, path in self.routes.items() if p in self.mobile}
        branches = [(start, ())]
        while branches and branches[0][0][0] != self.contact:
            next_layer = []
            for (colour, upper), word in branches:
                for new in sorted(self.neighbors[colour].intersection(self.mobile)):
                    if distance[new] != distance[colour] - 1:
                        continue
                    term = swap_term(1, 4 if new == upper else 0)
                    require(term.flux == -1 and term.right == 1, "Uncalibrated colour current")
                    edge = tuple(sorted((colour, new)))
                    current = term.flux if colour < new else -term.flux
                    next_layer.append(((new, colour if new == upper else upper), (*word, (*edge, current))))
            branches = next_layer
        require(bool(branches), "Missing return route")
        bare = Counter(state for state, _ in branches)
        charged = Counter((state, tuple(sorted(word))) for state, word in branches)
        require(all(count == 1 for count in charged.values()), "Different shortest routes share a field word")
        d = distance[start[0]]
        number = len(branches)
        plus_material = Fraction(sum(n * n for n in bare.values()), number**2)
        plus_dressed = Fraction(sum(n * n for n in charged.values()), number**2)
        # A uniformly controlled route and its uniform output projection each
        # contribute 1/sqrt(number). The parity records are conditional on success.
        contrast = Fraction(3, 4)
        scale = Fraction(number**2, 4**d)
        return {
            "first_colour_moment_order": 2 * d + 1,
            "bare_contrast": str(scale * contrast * plus_material),
            "sharp_electric_contrast": str(scale * contrast * plus_dressed),
            "return_paths": number,
            "terminal_material_words": len(bare),
            "return_plus_bare": str(plus_material),
            "return_plus_sharp_electric": str(plus_dressed),
            "joint_plus_odd_sector_contrast_bare": str(plus_material * contrast),
            "joint_plus_odd_sector_contrast_sharp_electric": str(plus_dressed * contrast),
        }


def columns(matrix):
    a = matrix.tocsc()
    return [tuple((int(a.indices[k]), int(a.data[k])) for k in range(a.indptr[i], a.indptr[i + 1]))
            for i in range(matrix.shape[1])]


def advance(operators, vector):
    result = defaultdict(int)
    for src, coefficient in vector.items():
        for dst, value in operators[src]:
            result[dst] += value * coefficient
    return result


def sector_bound(chamber, singlet, octet):
    """Cancel every common spatial matrix element and resolve the remaining site blocks."""
    difference = (kron(singlet, eye(2, dtype=np.int64), format="csr") - octet).tocoo()
    blocks = defaultdict(lambda: sp.zeros(2))
    for row, col, value in zip(difference.row, difference.col, difference.data, strict=True):
        require(row // 2 == col // 2, "Uncancelled motion in the sector difference")
        blocks[int(row) // 2][int(row) % 2, int(col) % 2] = sp.Rational(int(value), 4)
    spectra = {}
    for i, (colour, _) in enumerate(chamber.states):
        region = "contact" if colour == chamber.contact else "separated"
        block = blocks[i]
        if region in spectra:
            require(block == spectra[region][0], "Inhomogeneous colour block at equal contact count")
        else:
            spectra[region] = block, sorted(block.eigenvals())
    require(spectra["separated"][0] == sp.diag(0, 1)
            and spectra["contact"][1] == [sp.Rational(1, 2), sp.Rational(3, 2)],
            "The colour difference is outside its claimed bounds")
    return {region: list(map(str, levels)) for region, (_, levels) in spectra.items()}


def far_return(chamber):
    """Direct Born read of a coherent route pointer and the contact swap on full stock/flux records."""
    far = min(chamber.mobile, key=lambda p: (-len(chamber.routes[p]), p))
    site, upper = chamber.stage(far)
    paths = [(site,)]
    while paths[0][-1] != chamber.contact:
        paths = [(*path, peer) for path in paths for peer in sorted(chamber.neighbors[path[-1]])
                 if peer in chamber.mobile and len(chamber.routes[peer]) == len(chamber.routes[path[-1]]) - 1]
    edge_index = {e:i for i, e in enumerate(chamber.edges)}
    singlet = {p: (-1)**sum(x > y for i, x in enumerate(p) for y in p[i + 1:]) for p in permutations((1, 2, 3))}
    octet = {(1, 2, 1): 1, (2, 1, 1): -1}
    outcomes = {}
    for arm, colours in (("singlet", singlet), ("octet", octet)):
        grouped = defaultdict(Counter)
        for (a, b, c), sign in colours.items():
            for idx, path in enumerate(paths):
                stocks = [0] * len(chamber.neighbors)
                stocks[chamber.fixed], stocks[chamber.second], stocks[chamber.lower] = a, b, 5
                stocks[site], stocks[upper] = c, 4
                field = [0] * len(chamber.edges)  # Difference from a common balanced reference.
                for donor, receiver in zip(path, path[1:]):
                    j = edge_index[tuple(sorted((donor, receiver)))]
                    side = 1 if donor < receiver else -1
                    term = swap_term(stocks[donor], stocks[receiver], side * field[j])
                    stocks[donor], stocks[receiver], field[j] = term.left, term.right, side * term.flux
                for instrument, records in (("bare", ()), ("sharp_electric", tuple(field))):
                    key = (tuple(stocks), records)
                    grouped[instrument, "uniform"][key] += sign
                    grouped[instrument, "alternating"][key] += sign * (-1)**idx
        norm = len(colours) * len(paths)**2
        outcomes[arm] = {}
        for (instrument, phase), amplitudes in grouped.items():
            total = sum(v * v for v in amplitudes.values())
            exchanged = 0
            for (stocks, records), v in amplitudes.items():
                after = list(stocks)
                i, j = chamber.fixed, chamber.contact
                term = swap_term(stocks[i], stocks[j])
                require(term.flux == 0, "Read changed the terminal electric record")
                after[i], after[j] = term.left, term.right
                exchanged += v * amplitudes[tuple(after), records]
            accepted = Fraction(total, norm)
            odd = Fraction(total - exchanged, 2 * norm)
            outcomes[arm][instrument + "_" + phase] = list(map(str, (1 - accepted, odd, accepted - odd)))
    return {"site": site, "routes": len(paths), "pointer_order": ["no_plus", "plus_odd", "plus_even"],
            "probabilities": outcomes}


def ground_interval(matrix):
    """Certify the least eigenvalue by exact componentwise ratios on a positive integer vector."""
    # -H has nonnegative off-diagonals in both chosen bases. A positive inverse iterate
    # provides a certificate; the floating approximation alone supplies no bound.
    n = matrix.shape[0]
    weights = np.ones(n)
    if (matrix - matrix.T).nnz:
        weights[1::2] = np.sqrt(3)
    symmetric = matrix.multiply(weights[:, None]).multiply(1 / weights[None, :]).tocsr()
    require(np.max(np.abs((symmetric - symmetric.T).data), initial=0) < 1e-12, "Invalid Hermitian metric")
    eig = eigsh(symmetric, k=1, which="SA", v0=np.ones(n), tol=1e-12, return_eigenvectors=False)[0]
    solve = splu((matrix - (eig - 0.01) * eye(n)).tocsc()).solve
    vector = np.ones(n)
    for _ in range(12):
        vector = solve(vector)
        vector /= np.max(vector)
    v = [int(x * 10**60) for x in vector]
    require(min(v) > 0, "Missing positive ground certificate")
    ratios = []
    for i in range(n):
        total = 0
        for k in range(matrix.indptr[i], matrix.indptr[i + 1]):
            j, a = int(matrix.indices[k]), int(matrix.data[k])
            require(i == j or a <= 0, "Positive off-diagonal in a ground certificate")
            total += a * v[j]
        ratios.append(Fraction(total, 4 * v[i]))
    unit = 10**6
    low, high = min(ratios) * unit, max(ratios) * unit
    bounds = [low.numerator // low.denominator, -(-high.numerator // high.denominator)]
    require(bounds[1] - bounds[0] <= 2, "Unresolved ground line")
    return bounds


def report():
    data = source()
    chamber = Chamber(data)
    singlet, octet = chamber.operators()
    s_columns, o_columns = columns(singlet), columns(octet)
    rows = []
    profiles = data["all_destination_exact_means"]
    for a, b in zip(profiles["singlet"], profiles["octet"], strict=True):
        site = a["site"]
        state = chamber.stage(site)
        i = chamber.index[state]
        require(site == b["site"] and Fraction(int(singlet[i, i]), 4) == Fraction(a["exact_mean"])
                and Fraction(int(octet[2 * i, 2 * i]), 4) == Fraction(b["exact_mean"]),
                "The sector Hamiltonian does not reproduce the archived seam means")
        predicted = chamber.shortest_read(state)
        order = predicted["first_colour_moment_order"]
        bare = Fraction(predicted["bare_contrast"])
        # Direct full unpinned material powers in the two representations, with both octets active.
        sv, ov = {i: 1}, {2 * i: 1}
        for k in range(1, order + 1):
            sv = advance(s_columns, sv)
            ov = advance(o_columns, ov)
            diff = Fraction(sv.get(i, 0) - ov.get(2 * i, 0), 4**k)
            require(diff == (bare if k == order else 0), "Independent spectral moment differs from route count")
        rows.append({"colour_site": site, "neutral_site": state[1], "separation_contacts": a["distance_contacts"],
                     **predicted})
    return {"source_sha256": INPUT_SHA256, "manifest_sha256": REGISTRY,
            "owners_stationary_home_donor": data["owners_stationary_home_donor"],
            "mobile_configurations": len(chamber.states), "contact_site": chamber.contact,
            "contact_multiplet": tensor_lines(),
            "unrestricted_ground_intervals_millionths":
                {"singlet": ground_interval(singlet), "octet": ground_interval(octet)},
            "singlet_minus_full_octet_block_spectra": sector_bound(chamber, singlet, octet),
            "farthest_return_instrument": far_return(chamber),
            "destinations": rows}


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--verify", action="store_true")
    args = cli.parse_args()
    result = report()
    if args.verify:
        require(matches(HERE / "colour-channel.json", result), "Different colour spectroscopy")
        print("Verified two octet lines, 552 mobile configurations and all 24 first-distance contrasts.")
    else:
        print(json.dumps(result, indent=2))
