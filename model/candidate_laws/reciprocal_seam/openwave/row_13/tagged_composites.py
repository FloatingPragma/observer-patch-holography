"""Binding and breakup of three charge-tagged antisymmetric colour pairs."""

import argparse
from collections import Counter, defaultdict
from fractions import Fraction
from functools import cache
from hashlib import sha256
from itertools import combinations, permutations, product
import json
from math import prod
from pathlib import Path

from model.executable_model.carrier import CELL_SEAMS
from ...electric import CHARGE_THIRDS, swap_term
from ...particles.colour_binding import KAPPA, sign
from ..receipts import matches


HERE = Path(__file__).resolve().parent
SOURCE = HERE.parent / "row_12/colour_string_tests/separation-work.json"
SOURCE_SHA256 = "c42bc001873a865d964048336c51c8ece1d0c9e4643555ef655bc2333dc86a8c"
WITNESS = HERE.parent / "row_12/winding-colour-readout.json"
MANIFEST = HERE.parents[1] / "runs/level202-r7904/manifest.json"
# Each pair is oriented in ascending local port order.
PAIRS = ((0, 1), (5, 9), (7, 10))
WEAK_C, WEAK_B = 11, 4
HOME_BASE = 12


def require(condition, message):
    if not condition:
        raise ValueError(message)


def chamber():
    raw = SOURCE.read_bytes()
    require(sha256(raw).hexdigest() == SOURCE_SHA256, "Different separation chamber")
    source = json.loads(raw)
    witness = WITNESS.read_bytes()
    require(
        sha256(witness).hexdigest() == source["winding_readout_sha256"]
        and sha256(MANIFEST.read_bytes()).hexdigest() == source["native_manifest_sha256"],
        "Different electric release or source booking",
    )
    register = json.loads(witness)
    observers = register["observers"]
    owners = [observers[name] for name in ("stationary", "home", "donor")]
    require(owners == source["owners_stationary_home_donor"], "Wrong source, home or donor")
    edges = [(12 * i + a, 12 * i + b) for i in range(3) for a, b in CELL_SEAMS]
    home, stationary = observers["adjacent_mouths_home_stationary"]
    booked_home, donor = observers["booked_mouths_home_donor"]
    edges.extend([(stationary, 12 + home), (12 + booked_home, 24 + donor)])
    require(edges == [tuple(e) for e in source["edges"]], "Different release gateways or internal ports")
    custody = (WITNESS.parent / "winding-colour-custody.json").read_bytes()
    require(sha256(custody).hexdigest() == register["custody_receipt_sha256"], "Different custody census")
    case = next(c for c in json.loads(custody)["cases"] if (c["home"], c["donor"]) == tuple(owners[1:]))
    (exterior,) = [p for p in case["neighbours"] if p["owner"] not in owners]
    require(
        exterior["tests"]["mutually_enrolled"] and exterior["home_mouth"] not in (home, booked_home),
        "The third gateway lacks a registered exterior mouth",
    )
    third = {
        "home_port": exterior["home_mouth"],
        "peer_owner": exterior["owner"],
        "peer_port": exterior["peer_mouth"],
    }
    return owners, edges, third


def singlet(pairs):
    """Unnormalized integer coefficients of epsilon on three exterior-square colour tags."""
    colours = (1, 2, 3)
    word_length = max(p for pair in pairs for p in pair) + 1
    result = {}
    for missing in permutations(colours):
        for flips in product((False, True), repeat=3):
            word = [0] * word_length
            amplitude = sign(missing)
            for (a, b), omitted, flip in zip(pairs, missing, flips, strict=True):
                x, y = (v for v in colours if v != omitted)
                if flip:
                    x, y = y, x
                    amplitude = -amplitude
                word[a], word[b] = x, y
            result[tuple(word)] = amplitude
    require(len(result) == 48, "The three colour tags overlap")
    return result


def pairings(sites):
    if not sites:
        yield ()
        return
    a = sites[0]
    for i, b in enumerate(sites[1:], 1):
        for other in pairings(sites[1:i] + sites[i + 1 :]):
            yield ((a, b),) + other


def colour_checks():
    sites = tuple(sorted(p for pair in PAIRS for p in pair))
    state = singlet(PAIRS)
    # Equal multiplicities kill the two Cartan generators. Check each of the six
    # remaining matrix units by acting on every colour port of the same words.
    for word in state:
        require(all(word.count(v) == 2 for v in (1, 2, 3)), "Unbalanced total colour")
    for old, new in permutations((1, 2, 3), 2):
        out = Counter()
        for word, amp in state.items():
            for i in sites:
                if word[i] == old:
                    out[word[:i] + (new,) + word[i + 1 :]] += amp
        require(all(v == 0 for v in out.values()), "Nonzero total colour generator")
    alternatives = []
    for pairing in pairings(sites):
        other = singlet(pairing)
        amplitude = Fraction(sum(amp * state.get(word, 0) for word, amp in other.items()), 48)
        shared = len(set(pairing) & set(PAIRS))
        alternatives.append(
            {
                "pairs": [list(p) for p in pairing],
                "original_pairs": shared,
                "joint_antisymmetric_probability": str(amplitude**2),
            }
        )
    return alternatives


def edge_boundaries():
    """Minimize the sharp occupied-vacant count over sites in any number of complete cells."""
    within = []
    for n in range(9):
        within.append(
            min(
                sum((a in occupied) != (b in occupied) for a, b in CELL_SEAMS)
                for occupied in combinations(range(12), n)
            )
        )
    # Intercell bonds add nonnegative boundary, even when some gateways are closed.
    across = [0]
    for n in range(1, len(within)):
        across.append(min(within[i] + across[n - i] for i in range(1, n + 1)))
    return within, across


def partitions(n, least=1):
    if n == 0:
        yield ()
    for k in range(least, n + 1):
        for more in partitions(n - k, k):
            yield (k,) + more


def source_words(edges, weak_sites, red_control, base):
    colours = singlet(PAIRS)
    if red_control:
        colours = {tuple(int(v != 0) for v in next(iter(colours))): 1}
    size = 1 + max(max(edge) for edge in edges)
    source = {}
    for word, amp in colours.items():
        sites = [0] * size
        sites[base : base + len(word)] = word
        for w in weak_sites:
            sites[base + w] = 5
        source[tuple(sites)] = amp
    return source


def moments(edges, weak_sites, red_control=False, *, base=HOME_BASE):
    """Exact first two moments of the bonded observable on the complete native sharp-link word."""
    source = source_words(edges, weak_sites, red_control, base)
    norm = sum(v * v for v in source.values())
    # From a sharp link reference one application changes at most one seam.
    # Key -1 denotes the unchanged full pointer word.
    doubled = Counter()
    for word, amp in source.items():
        unchanged = (word, -1, 0)
        for i, (a, b) in enumerate(edges):
            left, right = word[a], word[b]
            if not (left or right):
                continue
            contrast = int(bool(left) != bool(right))
            doubled[unchanged] += (2 * KAPPA * contrast + 1) * amp
            moved = swap_term(left, right)
            destination = list(word)
            destination[a], destination[b] = moved.left, moved.right
            doubled[tuple(destination), i if moved.flux else -1, moved.flux] -= amp
    mean = Fraction(sum(v * doubled[w, -1, 0] for w, v in source.items()), 2 * norm)
    variance = Fraction(sum(v * v for v in doubled.values()), 4 * norm) - mean**2
    first = next(iter(source))
    charge = sum(CHARGE_THIRDS[v] for v in first)
    boundary = sum(bool(first[a]) != bool(first[b]) for a, b in edges)
    return mean, variance, charge, boundary


@cache
def upper_tail(edges, weak_sites, breakup):
    """A polynomial in the same dressed material operator tests support strictly above breakup."""
    source = source_words(edges, weak_sites, False, HOME_BASE)
    roots = (202, 220) if len(weak_sites) == 1 else (187, 200, 215)
    labels = (0, 1, 2, 3, 5)
    currents = {}
    for left, right in product(labels, repeat=2):
        term = swap_term(left, right, 0)
        require(
            (term.left, term.right, term.amplitude, term.collar) == (right, left, 1, None),
            "The material exchange differs from the prescribed full booking",
        )
        currents[left, right] = term.flux
    # Three bits per stock. The edge digits encode signed pointer changes relative
    # to the same input. A fourth action can change one seam at most 16 thirds.
    # Balanced radix 64 is injective throughout the calculation.
    require((len(roots) + 1) * max(map(abs, currents.values())) < 32, "Ambiguous signed field digits")
    bonds = [(3 * a, 3 * b, 6 * i) for i, (a, b) in enumerate(edges)]

    def column(word, field):
        """Exact nonzero entries of 2H on this material and electric column."""
        diagonal = 0
        for left, right, seam in bonds:
            p, q = (word >> left) & 7, (word >> right) & 7
            if p == q:
                continue
            diagonal += 1 + 2 * KAPPA * (bool(p) != bool(q))
            different = p ^ q
            swapped = word ^ (different << left) ^ (different << right)
            yield (swapped, field + (currents[p, q] << seam)), -1
        yield (word, field), diagonal

    state = {}
    for word, amplitude in source.items():
        packed_word = sum(label << (3 * i) for i, label in enumerate(word))
        state[packed_word, 0] = amplitude
    for root in roots:
        after = defaultdict(int)
        for (word, field), amp in state.items():
            after[word, field] -= root * amp
            for dest, entry in column(word, field):
                after[dest] += entry * amp
        state = {key: value for key, value in after.items() if value}
    norm = sum(v * v for v in state.values())
    quadratic = 0
    for key, amplitude in state.items():
        overlap = sum(entry * state.get(dest, 0) for dest, entry in column(*key))
        quadratic += amplitude * overlap
    rayleigh = Fraction(quadratic, 2 * norm)
    require(rayleigh > breakup, "Polynomial source does not witness above-threshold weight")
    degrees = Counter(p for edge in edges for p in edge)
    cap = (KAPPA + 1) * max(degrees.values()) * (6 + len(weak_sites))
    # 0 <= H <= cap in this number sector. Above T, (E-T) times the squared
    # polynomial is bounded by the positive denominator below.
    peak_squared = prod(max(abs(2 * breakup - root), abs(2 * cap - root)) ** 2 for root in roots)
    bound = (cap - breakup) * peak_squared
    source_norm = sum(v * v for v in source.values())
    probability = Fraction(norm, source_norm) * (rayleigh - breakup) / bound
    return {
        "roots_of_polynomial_in_2H": list(roots),
        "joint_words": len(state),
        "polynomial_norm_squared_on_normalized_source": str(Fraction(norm, source_norm)),
        "polynomial_rayleigh_quotient": str(rayleigh),
        "number_sector_energy_cap": cap,
        "strictly_above_breakup_weight_at_least": str(probability),
    }


def sector(edges, third, weak_sites, across):
    n = 6 + len(weak_sites)
    mean, variance, charge, boundary = moments(edges, weak_sites)
    red, red_variance, red_charge, _ = moments(edges, weak_sites, red_control=True)
    tags = (PAIRS[0], PAIRS[1] + ((WEAK_B,) if WEAK_B in weak_sites else ()), PAIRS[2] + (WEAK_C,))
    quark_sizes = tuple(map(len, tags))
    tag_charges = [
        sum(CHARGE_THIRDS[5] if p in weak_sites else CHARGE_THIRDS[1] for p in tag) for tag in tags
    ]
    require(charge == red_charge == sum(tag_charges), "Wrong charge on the tagged preparation")
    thresholds = [
        {"fragment_sizes": list(p), "floor": KAPPA * sum(across[i] for i in p)}
        for p in partitions(n)
        if len(p) > 1
    ]
    floor = KAPPA * across[n]
    breakup = min(r["floor"] for r in thresholds)
    named = min(KAPPA * (across[k] + across[n - k]) for k in quark_sizes)
    require(floor <= mean < breakup <= named, "The prepared mean fails the breakup bound")
    # All other added bonds start vacant at both ends and annihilate the source.
    # The norm of one H action determines its exact second moment.
    enlarged = edges + [(HOME_BASE + third["home_port"], 36 + third["peer_port"])]
    outer_mean, outer_variance, _, _ = moments(enlarged, weak_sites)
    require(
        outer_mean - mean == KAPPA + Fraction(1, 2)
        and outer_variance - variance == Fraction(1, 4)
        and outer_mean < breakup,
        "The exterior gateway changed the release certificate",
    )
    return {
        "weak_local_ports": list(weak_sites),
        "tag_local_ports": [list(tag) for tag in tags],
        "tag_sizes": list(quark_sizes),
        "tag_charge_thirds": tag_charges,
        "total_charge_thirds": charge,
        "occupied_vacant_bonds": boundary,
        "source_mean": str(mean),
        "source_variance": str(variance),
        "all_red_mean": str(red),
        "all_red_variance": str(red_variance),
        "complete_configuration_floor": floor,
        "disconnected_or_independent_floor": breakup,
        "one_named_quark_plus_two_floor": named,
        "three_independent_quarks_floor": KAPPA * sum(across[k] for k in quark_sizes),
        "all_fragment_partitions": thresholds,
        "subthreshold_spectral_weight_at_least": str(
            (breakup - mean) ** 2 / ((breakup - mean) ** 2 + variance)
        ),
        "above_breakup_witness": upper_tail(tuple(edges), tuple(weak_sites), breakup),
        "connected_at_every_exposure_at_least": str((breakup - mean) / (breakup - floor)),
        "all_home_gateways_open_mean": str(outer_mean),
        "all_home_gateways_open_variance": str(outer_variance),
        "subthreshold_with_exterior_at_least": str(
            (breakup - outer_mean) ** 2 / ((breakup - outer_mean) ** 2 + outer_variance)
        ),
        "connected_with_exterior_at_least": str((breakup - outer_mean) / (breakup - floor)),
    }


def report():
    owners, edges, third = chamber()
    within, across = edge_boundaries()
    return {
        "source_sha256": SOURCE_SHA256,
        "owners_stationary_home_donor": owners,
        "home_pairs_local": [list(p) for p in PAIRS],
        "released_seams": len(edges),
        "exterior_contact": third,
        "single_cell_boundary_floors_0_to_8": within,
        "arbitrary_complete_cells_boundary_floors_0_to_8": across,
        "singlet_pairing_reads": colour_checks(),
        "uud": sector(edges, third, (WEAK_C,), across),
        "udd": sector(edges, third, (WEAK_C, WEAK_B), across),
    }


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--verify", action="store_true")
    args = cli.parse_args()
    result = report()
    if args.verify:
        require(matches(HERE / "tagged-composites.json", result), "Different tagged-composite result")
        print("Verified both tagged singlets, all breakup partitions and fifteen rival pairings.")
    else:
        print(json.dumps(result, indent=2))
