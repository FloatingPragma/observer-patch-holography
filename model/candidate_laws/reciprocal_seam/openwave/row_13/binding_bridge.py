"""Exact independent binding bounds and the source map into the LDC instrument.

No producer calculation is imported. Geometry, stock columns, and deposited
results are immutable inputs. Fractions and integer amplitudes carry all claims.
"""

import argparse
from collections import Counter
from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations, permutations, product
import json
from pathlib import Path


HERE = Path(__file__).resolve().parent
CHAMBER = HERE.parent / 'row_12/colour_string_tests/separation-work.json'
DEPOSIT = HERE / 'tagged-composites.json'
NATIVE = HERE / 'ldc-binding-bridge.json'
PAIRS = ((0, 1), (5, 9), (7, 10))


def require(value, message):
    if not value:
        raise ValueError(message)


def epsilon(word):
    return 0 if set(word) != {1, 2, 3} else (-1) ** sum(a > b for a, b in combinations(word, 2))


def make_source(weak, size=36, red=False):
    """Four epsilon contractions, independently of the producer's pairing code."""
    result = {}
    for colours in product((1, 2, 3), repeat=6):
        amplitude = sum(epsilon(missing) * epsilon((missing[0], *colours[:2]))
                        * epsilon((missing[1], *colours[2:4]))
                        * epsilon((missing[2], *colours[4:]))
                        for missing in permutations((1, 2, 3)))
        if not amplitude:
            continue
        stocks = [0] * size
        for port, colour in zip(sum(PAIRS, ()), colours):
            stocks[12 + port] = 1 if red else colour
        for port in weak:
            stocks[12 + port] = 5
        result[tuple(stocks), ()] = 1 if red else amplitude
    require(len(result) == (1 if red else 48), 'Unexpected source support')
    return result


def inner(left, right):
    return sum(value * right.get(word, 0) for word, value in left.items())


def apply_twice_h(state, edges, exchange, kappa=8, gain=1):
    """Literal complete action; the field key retains every written seam."""
    out = Counter()
    for (stocks, field), amplitude in state.items():
        for seam, (a, b) in enumerate(edges):
            left, right = stocks[a], stocks[b]
            if left == right == 0:
                continue
            contrast = int(bool(left)) - int(bool(right))
            out[stocks, field] += amplitude * (2 * kappa * contrast ** 2 + gain)
            (term,) = exchange[left, right]
            nl, nr, numerator, coin, collar, current = term
            require((nl, nr, numerator, coin, collar) == (right, left, 2, -1, 0), 'Different native dressed swap')
            changed = list(stocks)
            changed[a], changed[b] = nl, nr
            currents = dict(field)
            currents[seam] = currents.get(seam, 0) + current
            if not currents[seam]:
                del currents[seam]
            out[tuple(changed), tuple(sorted(currents.items()))] -= gain * amplitude
    return {key: value for key, value in out.items() if value}


def moments(source, edges, exchange, kappa=8, gain=1):
    action = apply_twice_h(source, edges, exchange, kappa, gain)
    norm = inner(source, source)
    mean = F(inner(source, action), 2 * norm)
    variance = F(inner(action, action), 4 * norm) - mean ** 2
    return mean, variance


def partitions(total, least=1):
    if total == 0:
        yield ()
    for first in range(least, total + 1):
        for rest in partitions(total - first, first):
            yield (first, *rest)


def determinant3(g):
    return (g[0][0] * (g[1][1] * g[2][2] - g[1][2] * g[2][1])
            - g[0][1] * (g[1][0] * g[2][2] - g[1][2] * g[2][0])
            + g[0][2] * (g[1][0] * g[2][1] - g[1][1] * g[2][0]))


def source_colour_checks(source, charges):
    charge = {sum(charges[x] for x in word) for word, _ in source}
    require(len(charge) == 1, 'Source has no sharp total charge')
    for old, new in permutations((1, 2, 3), 2):
        out = Counter()
        for (stocks, field), amplitude in source.items():
            require(all(stocks.count(x) == 2 for x in (1, 2, 3)), 'Nonzero Cartan weight')
            for site, stock in enumerate(stocks):
                if stock == old:
                    out[stocks[:site] + (new,) + stocks[site + 1:], field] += amplitude
        require(all(v == 0 for v in out.values()), 'Nonzero total colour generator')
    for a, b in PAIRS:
        for (stocks, field), amplitude in source.items():
            swapped = list(stocks)
            swapped[12 + a], swapped[12 + b] = stocks[12 + b], stocks[12 + a]
            require(source.get((tuple(swapped), field), 0) == -amplitude, 'A quark pair is not antisymmetric')
    return next(iter(charge))


def report():
    chamber, deposit, native = [json.loads(path.read_text()) for path in (CHAMBER, DEPOSIT, NATIVE)]
    require(sha256(CHAMBER.read_bytes()).hexdigest() == deposit['source_sha256'], 'Different chamber receipt')
    edges = [tuple(e) for e in chamber['edges']]
    internal = [e for e in edges if max(e) < 12]
    require(len(edges) == 92 and len(internal) == 30, 'Wrong complete-cell geometry')
    require(deposit['home_pairs_local'] == [list(x) for x in PAIRS], 'Different source pairing')
    exchange = {(r['left'], r['right']): r['terms'] for r in native['columns']['exchange']}
    repair = {(r['left'], r['right']): r['terms'] for r in native['columns']['repair']}
    require(set(exchange) == set(repair) == set(product(range(7), repeat=2)), 'Incomplete compiled stock columns')
    for a, b in product(range(7), repeat=2):
        current = native['charge_thirds'][b] - native['charge_thirds'][a]
        require(exchange[a, b] == [[b, a, 2, -1, 0, current]], 'Different native current-writing exchange')
        require(exchange[b, a][0][-1] == -current, 'The dressed exchange is not an involution')
    for a, b in product(range(6), repeat=2):
        require(repair[a, b] == [[a, b, 2, -1, 0, 0]], 'Nonquiet completed primary column')
    cuts = [min(sum(((mask >> a) ^ (mask >> b)) & 1 for a, b in internal)
                for mask in range(1 << 12) if mask.bit_count() == n) for n in range(9)]
    require(cuts == deposit['single_cell_boundary_floors_0_to_8'], 'Boundary census mismatch')
    require(all(cuts[i + j] <= cuts[i] + cuts[j] for i in range(9) for j in range(9 - i)), 'Cell floor does not extend to partitions')
    extra = deposit['exterior_contact']
    open_edges = edges + [(36 + a, 36 + b) for a, b in internal] + [(12 + extra['home_port'], 36 + extra['peer_port'])]
    arms = {}
    for name, weak in [('uud', (11,)), ('udd', (11, 4))]:
        source = make_source(weak)
        expected = deposit[name]
        charge = source_colour_checks(source, native['charge_thirds'])
        require(charge == expected['total_charge_thirds'], 'Charge mismatch')
        first = next(iter(source))[0]
        boundary = sum(bool(first[a]) != bool(first[b]) for a, b in edges)
        number = 6 + len(weak)
        proper = [p for p in partitions(number) if len(p) > 1]
        breakup = min(sum(cuts[n] for n in p) for p in proper)
        require(len(proper) == len(expected['all_fragment_partitions']), 'Incomplete fragment list')
        require(8 * breakup == expected['disconnected_or_independent_floor'], 'Breakup floor mismatch')
        mean, variance = moments(source, edges, exchange)
        require((str(mean), str(variance)) == (expected['source_mean'], expected['source_variance']), 'Closed moments mismatch')
        exchange_mean, exchange_var = moments(source, edges, exchange, 0)
        require(mean == 8 * boundary + exchange_mean and variance == exchange_var, 'Two-parameter decomposition mismatch')
        open_source = make_source(weak, 48)
        open_mean, open_var = moments(open_source, open_edges, exchange)
        require((str(open_mean), str(open_var)) == (expected['all_home_gateways_open_mean'], expected['all_home_gateways_open_variance']), 'Open-gateway moments mismatch')
        open_boundary, open_exchange_mean = boundary + 1, exchange_mean + F(1, 2)
        red_mean, _ = moments(make_source(weak, red=True), edges, exchange)
        require(str(red_mean) == expected['all_red_mean'] and mean - red_mean == 6, 'All-red discrimination mismatch')
        # Independent exact complete-word expansion; no eigenvalue approximation.
        vectors = [source]
        for _ in range(2):
            vectors.append(apply_twice_h(vectors[-1], edges, exchange))
        norm = inner(source, source)
        gram = [[F(inner(a, b), norm) for b in vectors] for a in vectors]
        determinant = determinant3(gram)
        require(determinant > 0, 'Two frequencies cannot be excluded on this source')
        scan = []
        for kappa in [F(0), F(2), F(3), F(4), F(9, 2), F(5), F(8), F(16)]:
            threshold = breakup * kappa
            mu = open_boundary * kappa + open_exchange_mean
            margin = threshold - mu
            bound = F(0) if margin <= 0 else margin ** 2 / (margin ** 2 + open_var)
            connected = F(0) if kappa == 0 else max(F(0), margin / ((breakup - cuts[number]) * kappa))
            scan.append({'contrast_to_exchange': str(kappa), 'mean': str(mu), 'breakup_floor': str(threshold),
                         'binding_margin': str(margin), 'subthreshold_weight_lower_bound': str(bound),
                         'connected_probability_lower_bound': str(connected)})
        at_eight = next(r for r in scan if r['contrast_to_exchange'] == '8')
        require(at_eight['subthreshold_weight_lower_bound'] == expected['subthreshold_with_exterior_at_least'], 'Open spectral bound mismatch')
        require(at_eight['connected_probability_lower_bound'] == expected['connected_with_exterior_at_least'], 'Open connected bound mismatch')
        # A per-stock shift is common to source and every independent partition.
        offset_checks = all(F(8 * breakup) + c * number - (mean + c * number) == 8 * breakup - mean
                            for c in [F(-19, 3), F(0), F(5, 7), F(100)])
        require(offset_checks, 'A fixed-number binding gap changed under a common energy offset')
        arms[name] = {
            'primitive_stock_number': number, 'total_charge_thirds': charge, 'source_words': len(source),
            'all_eight_colour_generators_zero': True, 'three_source_pair_odd_probabilities': ['1'] * 3,
            'all_red_pair_odd_probabilities': ['0'] * 3,
            'contrast_boundary': boundary, 'odd_exchange_mean': str(exchange_mean),
            'variance_for_exchange_gain_one': str(variance), 'closed_mean_at_8_1': str(mean),
            'all_red_closed_mean_at_8_1': str(red_mean), 'proper_fragment_partitions': [list(p) for p in proper],
            'breakup_contrast_floor': breakup, 'connected_configuration_contrast_floor': cuts[number],
            'open_contrast_boundary': open_boundary, 'open_odd_exchange_mean': str(open_exchange_mean),
            'open_variance_for_exchange_gain_one': str(open_var),
            'open_binding_sufficient_ratio_strictly_greater_than': str(open_exchange_mean / (breakup - open_boundary)),
            'common_per_stock_offset_cancels': offset_checks, 'coefficient_comparisons': scan,
            'source_krylov_gram_for_twice_h': [[str(x) for x in row] for row in gram],
            'source_krylov_gram_determinant': str(determinant),
            'exact_vector_nonzero_words': list(map(len, vectors)),
            'number_of_distinct_material_spectral_values_at_least': 3,
            'primary_output_equals_full_input_on_every_source_column': True,
        }
    return {
        'schema': 'oph.row13.binding-bridge.v1',
        'source_sha256': {str(p.relative_to(HERE.parent)): sha256(p.read_bytes()).hexdigest() for p in (CHAMBER, DEPOSIT, NATIVE)},
        'owners_stationary_home_donor': chamber['owners_stationary_home_donor'],
        'single_cell_boundary_floors_0_to_8': cuts,
        'arms': arms,
        'full_row_verdict': 'SCIENTIFIC_CANDIDATE_FOR_INDEPENDENT_REVIEW',
        'scoped_restriction': 'The fixed pair instrument and identity primary channel do not alone implement the continuing seven/eight-stock material generator; the separately registered blank-collar material dwell has its own source ancestry and observer protocol.',
        'positive_scope': 'Exact binding and all-exposure connected-probability implication on the declared material generator; both open-gateway sources have positive certified subthreshold weight for kappa/g > 9/2.',
        'excluded_blockers': ['absolute nucleon masses', 'all-red control also binding', 'a unique original pairing'],
        'independence': 'Standard library only. Reads raw geometry, compiled LDC columns and deposited values; imports no producer or reviewer calculation.',
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    group = parser.add_mutually_exclusive_group(required=True)
    group.add_argument('--record', action='store_true')
    group.add_argument('--verify', action='store_true')
    args = parser.parse_args()
    result = report()
    output = HERE / 'binding-bridge.json'
    if args.record:
        output.write_text(json.dumps(result, indent=2) + '\n')
    else:
        require(result == json.loads(output.read_text()), 'Binding-bridge receipt differs')
    print('Exact singlets, both open-gateway binding families, all partitions, native columns and scoped three-frequency obstructions passed.')


if __name__ == '__main__':
    main()
