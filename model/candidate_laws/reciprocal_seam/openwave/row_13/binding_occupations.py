"""Unbiased finite source census for the three-quark binding criterion.

Every six-colour placement, one/two weak placement, and three-pair matching on
the twelve-port source cell is included. All three registered gateways remain
open. The inherited meter, never a target eigenvector, selects the classes.
"""

import argparse
from collections import Counter
from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path

from .binding_bridge import inner, make_source, moments, require


HERE = Path(__file__).resolve().parent
CHAMBER = HERE.parent / 'row_12/colour_string_tests/separation-work.json'
DEPOSIT = HERE / 'tagged-composites.json'
NATIVE = HERE / 'ldc-binding-bridge.json'
PREPARATION = HERE / 'binding-preparation.json'


def matchings(items):
    if not items:
        yield ()
    else:
        a = items[0]
        for i in range(1, len(items)):
            b = items[i]
            for rest in matchings(items[1:i] + items[i + 1:]):
                yield ((a, b), *rest)


def registered_source(colour_pairs, weak):
    # Relocate the independently contracted source; no new internal vector.
    seed = make_source((11,), 48)
    original = (0, 1, 5, 9, 7, 10)
    target = sum(colour_pairs, ())
    out = {}
    for (stocks, field), amplitude in seed.items():
        changed = [0] * 48
        for old, new in zip(original, target):
            changed[12 + new] = stocks[12 + old]
        for p in weak:
            changed[12 + p] = 5
        out[tuple(changed), field] = amplitude
    return out


def report():
    chamber, deposit, native, preparation = [json.loads(p.read_text()) for p in (CHAMBER, DEPOSIT, NATIVE, PREPARATION)]
    internal = [tuple(e) for e in chamber['edges'] if max(e) < 12]
    internal_set = {frozenset(e) for e in internal}
    extra = deposit['exterior_contact']
    edges = [tuple(e) for e in chamber['edges']] + [(36 + a, 36 + b) for a, b in internal]
    edges.append((12 + extra['home_port'], 36 + extra['peer_port']))
    gateways = [a - 12 if 12 <= a < 24 else b - 12 for a, b in edges if (12 <= a < 24) != (12 <= b < 24)]
    require(len(gateways) == len(set(gateways)) == 3, 'The complete source gateway menu differs')
    exchange = {(r['left'], r['right']): r['terms'] for r in native['columns']['exchange']}
    require(preparation['native_symmetry_herald']['accepted_basis_columns'] == 48, 'The colour source is unverified')
    original = (0, 1, 5, 9, 7, 10)
    colour_source = {tuple(stocks[12 + p] for p in original): a for (stocks, _), a in make_source((11,)).items()}
    colour_norm = inner(colour_source, colour_source)
    transpositions = list(combinations(range(6), 2))
    swap_vectors = []
    for a, b in transpositions:
        vector = {}
        for word, amplitude in colour_source.items():
            changed = list(word); changed[a], changed[b] = changed[b], changed[a]
            vector[tuple(changed)] = amplitude
        swap_vectors.append(vector)
    gram = [[inner(a, b) for b in swap_vectors] for a in swap_vectors]
    swap_means = [F(inner(colour_source, vector), colour_norm) for vector in swap_vectors]
    require(swap_means == [F(-1) if pair in [(0, 1), (2, 3), (4, 5)] else F(0) for pair in transpositions],
            'The native pair expectation identity differs')
    variance_cache = {}
    def colour_variance_numerator(mask):
        if mask not in variance_cache:
            used = [i for i in range(15) if mask & (1 << i)]
            mean = sum(swap_means[i] for i in used)
            numerator = sum(gram[i][j] for i in used for j in used) - colour_norm * mean ** 2
            require(numerator.denominator == 1 and numerator >= 0, 'Invalid exact colour variance')
            variance_cache[mask] = numerator.numerator
        return variance_cache[mask]
    # Actual complete six-qubit circuit, including its nonzero refusal on a
    # supported input. The ideal rank-one projector alone would give 1/729.
    colour_success = F(preparation['native_symmetry_herald']['finite_symmetry_selector']
                       ['uniform_independent_colour_success_probability'])
    require(colour_success == F(1, 1296), 'Different native preparation circuit')
    arms = {}
    for name, weak_count, threshold, floor in [('uud', 1, 120, 88), ('udd', 2, 128, 80)]:
        n = 6 + weak_count
        histogram = Counter()
        moment_histogram = Counter()
        examples = {}
        geometries = 0
        all_words = []
        for colour in combinations(range(12), 6):
            remaining = tuple(x for x in range(12) if x not in colour)
            pairings = list(matchings(colour))
            require(len(pairings) == 15, 'A pairing was omitted')
            for weak in combinations(remaining, weak_count):
                geometries += 1
                occupied = set(colour + weak)
                inside = sum(a in occupied and b in occupied for a, b in internal)
                boundary = 5 * n - 2 * inside + sum(p in occupied for p in gateways)
                weak_inside = sum(frozenset(pair) in internal_set for pair in combinations(weak, 2))
                for pairs in pairings:
                    pair_inside = sum(frozenset(pair) in internal_set for pair in pairs)
                    twice_mean = 17 * boundary + inside - weak_inside + pair_inside
                    ordered = sum(pairs, ())
                    mask = sum(1 << i for i, (a, b) in enumerate(transpositions)
                               if frozenset((ordered[a], ordered[b])) in internal_set)
                    colour_inside = mask.bit_count()
                    mixed_inside = inside - weak_inside - colour_inside
                    variance = F(boundary + mixed_inside, 4) + F(colour_variance_numerator(mask), 4 * colour_norm)
                    histogram[twice_mean] += 1
                    moment_histogram[twice_mean, variance] += 1
                    examples.setdefault(twice_mean, (pairs, weak, variance))
                    all_words.append((pairs, weak, twice_mean, variance))
        total = sum(histogram.values())
        require(geometries == (5544 if weak_count == 1 else 13860), 'Unbiased source count mismatch')
        require(total == 15 * geometries, 'Incomplete source census')
        # Independent exact full material/electric actions cover each distinct
        # measured mean, and the first/last source of the uniform enumeration.
        probes = [(example[0], example[1], mean, example[2]) for mean, example in sorted(examples.items())]
        probes.extend([all_words[0], all_words[-1]])
        for pairs, weak, twice_mean, predicted_variance in probes:
            mean, measured_variance = moments(registered_source(pairs, weak), edges, exchange)
            require((mean, measured_variance) == (F(twice_mean, 2), predicted_variance),
                    'Local seam moment census differs from complete-word action')

        accepted = {m: count for m, count in histogram.items() if m < 2 * threshold}
        accepted_count = sum(accepted.values())
        require(accepted_count > 0, 'The unbiased source has no binding-certified class')
        acceptance = colour_success * F(accepted_count, total)
        connected_average = sum(F(count, accepted_count) * F(2 * threshold - m, 2 * (threshold - floor))
                                for m, count in accepted.items())
        connected_minimum = min(F(2 * threshold - m, 2 * (threshold - floor)) for m in accepted)
        # The variance uses the exact native colour-swap Gram matrix. Boundary
        # hops and mixed-charge swaps write mutually orthogonal electric words.
        maximum = 54 * n
        def spectral_bound(m, variance):
            mean = F(m, 2)
            delta = threshold - mean
            return delta * delta / (delta * delta + variance)
        spectral_average = sum(F(count, accepted_count) * spectral_bound(m, variance)
                               for (m, variance), count in moment_histogram.items() if m < 2 * threshold)
        # This count is deliberately over all sampled initial colours, including
        # all symmetry refusals, rather than conditioned on a successful source.
        total_inputs = total * 729
        arms[name] = {
            'colour_sites': 6, 'weak_sites': weak_count,
            'spatial_stock_placements': geometries, 'pairings_per_placement': 15,
            'spatial_pairing_classes': total, 'colour_basis_words_per_class': 729,
            'total_equally_weighted_inputs': total_inputs,
            'all_gateway_ports_local': gateways,
            'twice_mean_histogram_all_classes': {str(k): v for k, v in sorted(histogram.items())},
            'mean_and_variance_histogram_all_classes': [{'twice_mean': m, 'variance': str(v), 'classes': count}
                                                       for (m, v), count in sorted(moment_histogram.items())],
            'whole_record_mean_crosschecks': len(probes),
            'symmetry_herald_probability_per_class': str(colour_success),
            'energy_selected_classes': accepted_count,
            'energy_rejected_classes_after_symmetry_herald': total - accepted_count,
            'selection_rule': 'accept the class iff its native meter mean is strictly below every primitive breakup threshold',
            'total_success_probability': str(acceptance),
            'total_refusal_probability': str(1 - acceptance),
            'conditional_all_exposure_connected_probability_at_least': str(connected_average),
            'worst_accepted_class_all_exposure_connected_probability_at_least': str(connected_minimum),
            'conditional_all_exposure_connected_and_random_three_pair_odd_probability_at_least': str(connected_average / 5),
            'unconditional_all_exposure_connected_and_random_three_pair_odd_probability_at_least': str(acceptance * connected_average / 5),
            'conditional_stable_spectral_weight_at_least': str(spectral_average),
            'unconditional_stable_spectral_weight_at_least': str(acceptance * spectral_average),
            'uniform_material_norm_upper_bound': maximum,
            'energy_selection_is_classical_preparation_record_filter': True,
            'no_claim_of_exact_below_threshold_projector_or_unit_survival': True,
        }
    return {
        'schema': 'oph.row13.unbiased-occupations.v1',
        'input_sha256': {str(p.relative_to(HERE.parent)): sha256(p.read_bytes()).hexdigest() for p in (CHAMBER, DEPOSIT, NATIVE, PREPARATION)},
        'source_rule': 'Uniform six colour sites, uniform disjoint weak site set, uniform perfect matching, uniform independent colour words; all draws and refusals retained.',
        'mean_identity': '2 mean(H) = 17 occupied_boundary + occupied_internal_edges - weak_weak_edges + nominated_colour_pair_edges',
        'variance_identity': 'Var(H) = (occupied_boundary + colour_weak_edges)/4 + Var(sum of internal colour transpositions)/4',
        'native_colour_swap_gram_numerator': gram,
        'native_colour_swap_gram_denominator': colour_norm,
        'source_colours_are_measured_by_rank_one_symmetry_herald_not_inserted_as_a_target_vector': True,
        'thresholds_from_all_primitive_breakup_partitions': {'uud': 120, 'udd': 128},
        'arms': arms,
        'scope': 'All positions on the source cell and all quark pairings are sampled before meter selection. Binding is a theorem about their subsequent declared H exposure, including complete vacant exterior extensions.',
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    choice = parser.add_mutually_exclusive_group(required=True)
    choice.add_argument('--record', action='store_true')
    choice.add_argument('--verify', action='store_true')
    args = parser.parse_args()
    value = report()
    output = HERE / 'binding-occupations.json'
    if args.record:
        output.write_text(json.dumps(value, indent=2) + '\n')
    else:
        require(value == json.loads(output.read_text()), 'Unbiased occupation receipt differs')
    print('291060 uniform spatial/pairing classes, native complete-word mean controls, all refusals and continuing joint signatures passed.')


if __name__ == '__main__':
    main()
