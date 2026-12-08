"""Finite symmetry herald and complete energy-selection instrument for row 13.

The symmetry projector is calculated from whole-stock permutations, not from
the desired vector. The energy filter is a finite controlled-unitary circuit.
Every selector outcome is retained. Its local operations are the compiled LDC
stock exchanges and a phase on the registered sharp load-contrast comparison.
"""

import argparse
from array import array
from collections import Counter, deque
from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations, permutations, product
import json
from pathlib import Path

from .binding_bridge import apply_twice_h, inner, make_source, require


HERE = Path(__file__).resolve().parent
NATIVE = HERE / 'ldc-binding-bridge.json'
CHAMBER = HERE.parent / 'row_12/colour_string_tests/separation-work.json'
ARCHIVE = HERE / 'archived-sources.json'
DEPOSIT = HERE / 'tagged-composites.json'
COLOUR_PORTS = (0, 1, 5, 9, 7, 10)
COLOUR_PAIRS = ((0, 1), (2, 3), (4, 5))
CASIMIRS = (0, 3, 6, 8, 12, 18)


def clean(v):
    return {x: a for x, a in v.items() if a}


def swap(v, a, b):
    result = {}
    for word, amplitude in v.items():
        w = list(word)
        w[a], w[b] = w[b], w[a]
        result[tuple(w)] = amplitude
    return result


def add(v, w, factor=1):
    result = Counter(v)
    for word, amplitude in w.items():
        result[word] += factor * amplitude
    return clean(result)


def casimir(v):
    # Six fundamental colours: 6*(4/3) + sum_{a<b}(S_ab - 1/3).
    result = {w: 3 * a for w, a in v.items()}
    for a, b in combinations(range(6), 2):
        result = add(result, swap(v, a, b))
    return result


def casimir_zero(v):
    for value in CASIMIRS[1:]:
        v = {w: -a / value for w, a in add(casimir(v), v, -value).items()}
    return clean(v)


def odd_pairs(v):
    for a, b in COLOUR_PAIRS:
        v = {w: a / 2 for w, a in add(v, swap(v, a, b), -1).items()}
    return v


def symmetry_selector(columns):
    """Six selector qubits compile (3/4) times the rank-one projector.

    The 48 terms are three pair-odd factors followed by the antisymmetrizer
    of the three pair blocks. Sixteen cancelling identity terms fill 64 slots.
    """
    actions = []
    for pair_order in permutations(range(3)):
        sign = (-1) ** sum(a > b for a, b in combinations(pair_order, 2))
        for mask in range(8):
            order = list(range(6))
            for p in range(3):
                if mask & (1 << p):
                    order[2*p], order[2*p+1] = order[2*p+1], order[2*p]
            mapped = tuple(j for p in pair_order for j in order[2*p:2*p+2])
            actions.append((mapped, sign * (-1) ** mask.bit_count()))
    actions.extend([(tuple(range(6)), 1)] * 8)
    actions.extend([(tuple(range(6)), -1)] * 8)
    require(len(actions) == 64, 'Incomplete native symmetry selector')
    uniform_weights = [0] * 64
    for word, projection in columns.items():
        out = {}
        for choice, (order, sign) in enumerate(actions):
            result = tuple(word[i] for i in order)
            if result not in out:
                out[result] = [0] * 64
            out[result][choice] += sign
        success = {}
        norm = 0
        for result, values in out.items():
            width = 1
            while width < 64:
                for start in range(0, 64, 2*width):
                    for i in range(start, start+width):
                        x, y = values[i], values[i+width]
                        values[i], values[i+width] = x+y, x-y
                width *= 2
            for i, amplitude in enumerate(values):
                uniform_weights[i] += amplitude * amplitude
                norm += amplitude * amplitude
            if values[0]:
                success[result] = F(values[0], 64)
        require(norm == 64**2, 'A native symmetry-selector outcome was lost')
        require(success == {w: F(3, 4) * a for w, a in projection.items()}, 'Native selector does not compile the symmetry projector')
    denominator = 64**2 * len(columns)
    require(sum(uniform_weights) == denominator, 'Uniform native symmetry preparation lost probability')
    probability = F(uniform_weights[0], denominator)
    require(probability == F(1, 1296), 'Unexpected finite native-herald probability')
    def compilation(order, sign):
        current = list(range(6))
        transpositions = []
        for place, wanted in enumerate(order):
            if current[place] != wanted:
                peer = current.index(wanted)
                current[place], current[peer] = current[peer], current[place]
                transpositions.append([place, peer])
        require(tuple(current) == order, 'Permutation circuit differs from its selector term')
        return {'permutation': list(order), 'sign': sign, 'native_colour_transpositions': transpositions}
    return {'selector_qubits': 6, 'selector_dimension': 64,
            'native_signed_permutation_terms': [compilation(order, sign) for order, sign in actions],
            'success_operator': '3/4 times the joint three-pair and colour-singlet projector',
            'all_input_columns_checked': len(columns),
            'uniform_complete_outcome_weight_numerators': uniform_weights,
            'uniform_complete_outcome_weight_common_denominator': denominator,
            'uniform_independent_colour_success_probability': str(probability),
            'uniform_independent_colour_refusal_probability': str(1-probability),
            'success_probability_for_each_supported_basis': '3/256',
            'uses_spectral_or_target_vector_oracle': False}


def path_between(a, b, edges):
    graph = [set() for _ in range(12)]
    for x, y in edges:
        graph[x].add(y); graph[y].add(x)
    queue = deque([(a,)])
    visited = {a}
    while queue:
        path = queue.popleft()
        if path[-1] == b:
            return path
        for neighbour in sorted(graph[path[-1]] - visited):
            visited.add(neighbour)
            queue.append((*path, neighbour))
    raise ValueError('No native internal route')


def symmetry_herald(native, chamber, archive):
    exchange = {(row['left'], row['right']): row['terms'][0] for row in native['columns']['exchange']}
    internal = [tuple(e) for e in chamber['edges'] if max(e) < 12]
    routes = {}
    for a, b in combinations(range(6), 2):
        path = path_between(COLOUR_PORTS[a], COLOUR_PORTS[b], internal)
        forward = list(zip(path, path[1:]))
        routes[a, b] = forward + list(reversed(forward[:-1]))
    words = list(product((1, 2, 3), repeat=6))
    # Actual local columns implement every permutation used by the Casimir.
    # Reversible route intermediates are restored, including all weak stocks.
    for weak in [(11,), (11, 4)]:
        for word in words:
            stock = [0] * 12
            for port, colour in zip(COLOUR_PORTS, word):
                stock[port] = colour
            for port in weak:
                stock[port] = 5
            for (a, b), route in routes.items():
                result, field = stock.copy(), Counter()
                for x, y in route:
                    left, right, numerator, coin, collar, current = exchange[result[x], result[y]]
                    require((numerator, coin, collar) == (2, -1, 0), 'Nonnative routing column')
                    result[x], result[y] = left, right
                    seam = tuple(sorted((x, y)))
                    field[seam] += current if x < y else -current
                expected = stock.copy()
                expected[COLOUR_PORTS[a]], expected[COLOUR_PORTS[b]] = stock[COLOUR_PORTS[b]], stock[COLOUR_PORTS[a]]
                require(result == expected and not any(field.values()), 'A colour comparison changed its route or field')

    # The unbiased census moves the six colour sites. Verify all 66 possible
    # endpoint pairs with every intermediate stock, including the double.
    arbitrary_route_checks = 0
    all_routes = []
    for a, b in combinations(range(12), 2):
        path = path_between(a, b, internal)
        forward = list(zip(path, path[1:]))
        route = forward + list(reversed(forward[:-1]))
        all_routes.append({'endpoints': [a, b], 'seams': [list(e) for e in route]})
        for ca, cb in product((1, 2, 3), repeat=2):
            for middle in product(range(7), repeat=len(path) - 2):
                stock = [0] * 12
                for port, value in zip(path, (ca, *middle, cb)):
                    stock[port] = value
                result, field = stock.copy(), Counter()
                for x, y in route:
                    left, right, numerator, coin, collar, current = exchange[result[x], result[y]]
                    require((numerator, coin, collar) == (2, -1, 0), 'A routed intermediate changed the operation')
                    result[x], result[y] = left, right
                    field[tuple(sorted((x, y)))] += current if x < y else -current
                expected = stock.copy(); expected[a], expected[b] = cb, ca
                require(result == expected and not any(field.values()), 'An arbitrary colour route retained a stock or electric change')
                arbitrary_route_checks += 1

    columns = {word: casimir_zero(odd_pairs({word: F(1)})) for word in words}
    nonzero = {word: column for word, column in columns.items() if column}
    require(len(nonzero) == 48, 'Different symmetry-selected source count')
    basis, vector = next(iter(nonzero.items()))
    pivot, value = next(iter(vector.items()))
    for word, column in columns.items():
        ratio = column.get(pivot, 0) / value
        require(column == clean({w: ratio * a for w, a in vector.items()}), 'The joint symmetry projector is not rank one')
        for w, amplitude in column.items():
            require(amplitude == columns[w].get(word, 0), 'The joint symmetry projector is not self-adjoint')
        require(not casimir(column), 'A successful source has nonzero total colour')
        for a, b in COLOUR_PAIRS:
            require(swap(column, a, b) == {w: -x for w, x in column.items()}, 'A successful source loses a quark tag')
    require(sum(columns[word].get(word, 0) for word in words) == 1, 'Joint projector has incorrect trace')
    # Hermitian, rank one, and trace one imply exact idempotence. Verify directly
    # on one spanning output as an independent normalization check.
    require(casimir_zero(odd_pairs(vector)) == vector, 'Repeated symmetry herald changes the accepted state')
    selector = symmetry_selector(columns)

    first = archive['six_colour_chamber_sources']['first_nonzero_group']
    groups = []
    for entry in archive['six_colour_chamber_sources']['groups']:
        word = tuple(entry['basis'])
        output = columns[word]
        probability = inner(output, output)
        require(str(probability) == entry['projector_probability'], 'Native symmetry process disagrees with archived selection')
        groups.append({'group': entry['group'], 'basis': list(word), 'success_probability': str(probability),
                       'complement_probability': str(1 - probability),
                       'finite_selector_success_probability': str(F(9, 16) * probability),
                       'finite_selector_refusal_probability': str(1 - F(9, 16) * probability)})
    accepted = [entry for entry in groups if F(entry['success_probability'])]
    require(len(accepted) == 4 and accepted[0]['group'] == first, 'Different source archive census')
    source = make_source((11,))
    reduced = {tuple(stocks[12 + p] for p in COLOUR_PORTS): F(a) for (stocks, _), a in source.items()}
    first_output = columns[tuple(accepted[0]['basis'])]
    scale = first_output[next(iter(reduced))] / reduced[next(iter(reduced))]
    require(first_output == {w: scale * a for w, a in reduced.items()}, 'Symmetry process differs from the independently contracted source')
    return {
        'instrument': 'joint zero total-colour Casimir and three disjoint odd pair outcomes; complement retained',
        'casimir': '3 I + sum of all 15 colour transpositions',
        'singlet_projector_roots': list(CASIMIRS[1:]),
        'all_basis_columns': len(words), 'accepted_basis_columns': len(nonzero),
        'joint_projector_rank': 1, 'joint_projector_trace': '1',
        'finite_symmetry_selector': selector,
        'all_columns_checked_hermitian_idempotent_colour_singlet_and_three_pair_odd': True,
        'native_internal_permutation_routes': [{'indices': list(k), 'seams': [list(e) for e in v]} for k, v in routes.items()],
        'complete_native_routing_checks': len(words) * len(routes) * 2,
        'all_route_stocks_and_electric_records_restored': True,
        'all_source_cell_endpoint_routes': all_routes,
        'arbitrary_endpoint_and_intermediate_stock_checks': arbitrary_route_checks,
        'arbitrary_endpoint_routes_restore_every_intermediate_stock_and_field': True,
        'source_groups': groups,
        'number_of_successful_archived_groups': len(accepted),
        'conditional_success_on_each_supported_basis': '1/48',
        'first_supported_group': first,
    }


def finite_filter(source, edges, exchange, threshold, floor):
    """The 11-qubit uniform selector yields I - H/1024.

    Choose 8 copies of each contrast sign and one of each dressed swap.
    Fill the remaining selector entries with identity. A second Hadamard bank
    gives all 2**11 outcomes. No spectral eigenvector or spectral oracle enters.
    """
    size = 2048
    identity_copies = size - 9 * len(edges)
    require(identity_copies >= 0, 'The selected finite circuit needs a larger ancilla')
    actions = [('I', -1)] * identity_copies
    for seam in range(len(edges)):
        actions.extend([('Z', seam)] * 8)
        actions.append(('S', seam))
    require(len(actions) == size, 'Incomplete selector circuit')
    # Columns of the complete output retain both the selector and all records.
    output = {}
    for selector, (kind, seam) in enumerate(actions):
        for (stocks, field), amplitude in source.items():
            if kind == 'I':
                word, sign = (stocks, field), 1
            else:
                a, b = edges[seam]
                if kind == 'Z':
                    word, sign = (stocks, field), (-1) ** (int(bool(stocks[a])) != int(bool(stocks[b])))
                else:
                    (term,) = exchange[stocks[a], stocks[b]]
                    left, right, numerator, coin, collar, current = term
                    require((numerator, coin, collar) == (2, -1, 0), 'Nonnative selector exchange')
                    changed = list(stocks); changed[a], changed[b] = left, right
                    currents = dict(field); currents[seam] = currents.get(seam, 0) + current
                    if not currents[seam]:
                        del currents[seam]
                    word, sign = (tuple(changed), tuple(sorted(currents.items()))), 1
            if word not in output:
                output[word] = array('q', [0]) * size
            output[word][selector] += sign * amplitude
    probabilities = [0] * size
    success = {}
    for word, values in output.items():
        width = 1
        while width < size:
            for start in range(0, size, 2 * width):
                for offset in range(width):
                    a, b = start + offset, start + offset + width
                    x, y = values[a], values[b]
                    values[a], values[b] = x + y, x - y
            width *= 2
        for i, amplitude in enumerate(values):
            probabilities[i] += amplitude * amplitude
        if values[0]:
            success[word] = values[0]
    source_norm = inner(source, source)
    normalization = size ** 2 * source_norm
    require(sum(probabilities) == normalization, 'The finite selector instrument lost an outcome')
    first = apply_twice_h(source, edges, exchange)
    expected = add({w: size * a for w, a in source.items()}, first, -1)
    require(success == expected, 'Selector success is not I - H/1024')
    continuation = apply_twice_h(success, edges, exchange)
    norm = inner(success, success)
    mean = F(inner(success, continuation), 2 * norm)
    variance = F(inner(continuation, continuation), 4 * norm) - mean ** 2
    margin = threshold - mean
    require(margin > 0, 'Finite observer selection lost the binding margin')
    connected = margin / (threshold - floor)
    subthreshold = margin ** 2 / (margin ** 2 + variance)
    return {
        'selector_qubits': 11, 'selector_dimension': size,
        'identity_choices': identity_copies, 'contrast_sign_choices': 8 * len(edges),
        'dressed_exchange_choices': len(edges),
        'success_operator': 'I - H/1024',
        'uses_spectral_eigenvector_or_energy_threshold_oracle': False,
        'complete_outcome_weight_numerators': probabilities,
        'complete_outcome_weight_common_denominator': normalization,
        'probability_sum': '1', 'success_probability': str(F(probabilities[0], normalization)),
        'complement_probability': str(1 - F(probabilities[0], normalization)),
        'successful_complete_material_electric_words': len(success),
        'conditional_mean': str(mean), 'conditional_variance': str(variance),
        'breakup_floor': threshold,
        'all_exposure_connected_probability_at_least': str(connected),
        'all_exposure_connected_and_random_three_pair_odd_probability_at_least': str(connected / 5),
        'spectral_weight_below_breakup_at_least': str(subthreshold),
        'scope': 'Finite energy-biased herald, not an exact cutoff projector. Binding follows from its measured moments on the declared continuing H.',
    }


def report():
    native, chamber, archive, deposit = [json.loads(p.read_text()) for p in (NATIVE, CHAMBER, ARCHIVE, DEPOSIT)]
    source = symmetry_herald(native, chamber, archive)
    internal = [tuple(e) for e in chamber['edges'] if max(e) < 12]
    extra = deposit['exterior_contact']
    edges = [tuple(e) for e in chamber['edges']] + [(36 + a, 36 + b) for a, b in internal]
    edges.append((12 + extra['home_port'], 36 + extra['peer_port']))
    exchange = {(row['left'], row['right']): row['terms'] for row in native['columns']['exchange']}
    filters = {}
    for name, weak, threshold, floor in [('uud', (11,), 120, 88), ('udd', (11, 4), 128, 80)]:
        filters[name] = finite_filter(make_source(weak, 48), edges, exchange, threshold, floor)
    return {
        'schema': 'oph.row13.binding-preparation.v1',
        'input_sha256': {str(p.relative_to(HERE.parent)): sha256(p.read_bytes()).hexdigest() for p in (NATIVE, CHAMBER, ARCHIVE, DEPOSIT)},
        'native_symmetry_herald': source,
        'open_gateway_complete_cells': 4,
        'open_gateway_native_seams': len(edges),
        'finite_energy_selector': filters,
        'declared_apparatus': 'Native permutation routes, joint colour and pair-parity comparison, 11-qubit coherent selector, signed contrast phase, and the predeclared continuous blank-collar material dwell.',
        'not_claimed': 'The shipped fixed weak-pair runtime alone implements this many-stock observer protocol, or the archived primary-only schedule executes a continuous dwell.',
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    choice = parser.add_mutually_exclusive_group(required=True)
    choice.add_argument('--record', action='store_true')
    choice.add_argument('--verify', action='store_true')
    args = parser.parse_args()
    value = report()
    output = HERE / 'binding-preparation.json'
    if args.record:
        output.write_text(json.dumps(value, indent=2) + '\n')
    else:
        require(value == json.loads(output.read_text()), 'Binding preparation receipt differs')
    print('729 complete 64-outcome native symmetry instruments, 26676 restored routes, all 4096 energy-selector outcomes, and both continuing binding certificates passed.')


if __name__ == '__main__':
    main()
